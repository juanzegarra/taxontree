# Author: Juan Zegarra
# Date 10/11/26
#
# Trains models (supervised tree-HMM, LightGBM, bidirectional GNN) to classify the internal nodes of
# TreeFam gene trees (phyloXML, nodes annotated with duplication/speciation events) as duplication
# vs. speciation, using tree-derived features (depth, branch length, LCA from the taxallnomy
# taxonomy, species overlap, support).
#
# Example:
#   python smartree.py --workdir treefam_family_data --model all --cache trees.pkl

import argparse
import os
import pickle
import traceback
import warnings
from collections import Counter, defaultdict

import numpy as np
import pandas as pd
from Bio import Phylo
from sklearn.metrics import (average_precision_score, f1_score,
                             precision_recall_curve, roc_auc_score)
from sklearn.model_selection import GroupShuffleSplit
from sqlalchemy import BigInteger, String, create_engine, func, select
from sqlalchemy.orm import DeclarativeBase, Mapped, Session, mapped_column

# ----------------------------------------------------------------------------------------------
# Defaults (all can be overridden from the command line)
# ----------------------------------------------------------------------------------------------
TAXALLNOMY_FILE = "/home/juanzegarra71/taxallnomy/taxallnomy_data/taxallnomy_tree_all.tab"
WORKDIR = "/home/juanzegarra71/bioinfo/smartree/treefam_family_data"
TAX_MAP = "/home/juanzegarra71/taxallnomy/taxallnomy_lin_name.tab"
DB_NAME = "taxonomic_mapping.db"

# Per-node features, in the column order of tree_dict["X"]
FEATURES = ["depth", "branch_length", "lca_depth", "lca_diff", "overlap", "log_n_species", "confidence"]


# ----------------------------------------------------------------------------------------------
# Taxonomy name -> taxid database
# ----------------------------------------------------------------------------------------------
class Base(DeclarativeBase):
    pass


class TaxMap(Base):
    __tablename__ = "tax_map"

    taxid: Mapped[int] = mapped_column(BigInteger(), primary_key=True)
    tax_name: Mapped[str] = mapped_column(String(100), nullable=False, index=True)


def build_database(engine, tax_map_file):
    rows, skipped = {}, 0
    with open(tax_map_file) as fin:
        counter = 0
        for line in fin:
            parts = line.rstrip("\n").split("\t")
            if len(parts) != 43 or not parts[0].isdigit():     # header or malformed line
                skipped += 1
                continue
            rows[int(parts[0])] = parts[33][:100]
    with Session(engine) as session:
        session.add_all(TaxMap(taxid=k, tax_name=v) for k, v in rows.items())
        session.commit()
    print(f"[db] {len(rows)} taxa loaded, {skipped} lines skipped")


def open_database(db_name, tax_map_file):
    engine = create_engine(f"sqlite:///{db_name}")
    Base.metadata.create_all(engine)
    with Session(engine) as session:
        empty = session.scalar(select(func.count()).select_from(TaxMap)) == 0
    if empty:
        build_database(engine, tax_map_file)
    return engine


# ----------------------------------------------------------------------------------------------
# Tree annotation: taxid per leaf, LCA per internal node, species overlap
# ----------------------------------------------------------------------------------------------
def get_trees(directory):
    return sorted(os.path.join(directory, f) for f in os.listdir(directory)
                  if f.endswith(".phyloxml.xml"))


def leaf_taxid(clade, session):
    """NCBI taxid of a leaf: from <taxonomy><id> when available, else by scientific name."""
    tax = clade.taxonomies[0] if clade.taxonomies else None
    if tax is not None and tax.id is not None and str(tax.id.value).isdigit():
        return int(tax.id.value)
    name = tax.scientific_name if tax is not None and tax.scientific_name else clade.name
    if name is None:
        return None
    return session.scalar(select(TaxMap.taxid).where(TaxMap.tax_name == name))


def lineage(taxid, parent_dict):
    """[taxid, parent, ..., root] following parent_dict (keys must be the same type as taxid)."""
    path, seen = [taxid], {taxid}
    while path[-1] in parent_dict:
        nxt = parent_dict[path[-1]]
        if nxt in seen:
            break
        path.append(nxt)
        seen.add(nxt)
    return path


def lca_from_lineages(lineages):
    common = set(lineages[0]).intersection(*lineages[1:])
    for taxid in lineages[0]:            # lineages[0] is ordered from specific to root
        if taxid in common:
            return taxid
    return None


def annotate_tree(tree, session, parent_dict):
    """Set on every clade: taxid, lineage, species (set), n_species, lca_depth, lca_diff, overlap.

    Leaves: taxid is the species. Internal nodes: taxid is the LCA of the children's taxa.
    lca_depth = number of taxa from the node's taxon to the root (larger = more specific).
    lca_diff  = min over children of (child lca_depth - node lca_depth). It is 0 when some child
                already spans the same taxon as the node (duplication-like), >0 for a speciation.
    overlap   = species present in >= 2 children / species in the node (works for polytomies).
    Postorder guarantees children are annotated before their parent.
    """
    missing = 0
    for node in tree.find_clades(order="postorder"):
        if node.is_terminal():
            taxid = leaf_taxid(node, session)
            missing += taxid is None
            node.taxid = taxid
            node.lineage = lineage(taxid, parent_dict) if taxid is not None else []
            node.species = {taxid if taxid is not None else node.name}
            node.n_species = 1
            node.overlap = np.nan
            node.lca_diff = np.nan
        else:
            kids = node.clades
            lins = [c.lineage for c in kids if c.lineage]
            node.taxid = lca_from_lineages(lins) if lins else None
            node.lineage = lineage(node.taxid, parent_dict) if node.taxid is not None else []
            counts = Counter()
            for c in kids:
                counts.update(c.species)
            node.species = set(counts)
            node.n_species = len(counts)
            node.overlap = sum(v > 1 for v in counts.values()) / len(counts)
            kid_depths = [len(c.lineage) for c in kids if c.lineage]
            node.lca_diff = (min(kid_depths) - len(node.lineage)) if kid_depths and node.lineage else np.nan
        node.lca_depth = len(node.lineage) if node.lineage else np.nan
    return missing


def fill_tree_depths(tree):
    depths = tree.depths(unit_branch_lengths=True)
    return {id(clade): depth for clade, depth in depths.items()}


# ----------------------------------------------------------------------------------------------
# Flatten a tree into arrays (parent / children indices, features, labels)
# ----------------------------------------------------------------------------------------------
def _num(v):
    return np.nan if v is None else float(v)


def get_confidence(clade):
    if not clade.confidences:
        return np.nan
    v = float(clade.confidences[0])
    return v / 100.0 if v > 1.0 else v          # assumes bootstrap-style 0-100 or 0-1


def get_label(clade):
    """1 = duplication, 0 = speciation (internal nodes without an <events> block count as 0)."""
    ev = getattr(clade, "events", None)
    if ev is None:
        return 0
    return int((ev.duplications or 0) > 0 or ev.type == "duplication")


def format_tree(tree, family):
    depth_dict = fill_tree_depths(tree)
    clades = list(tree.find_clades(order="preorder"))     # parents always come before children
    idx = {id(c): i for i, c in enumerate(clades)}
    n = len(clades)
    parent = np.full(n, -1, dtype=int)
    children = [[] for _ in range(n)]
    is_leaf = np.zeros(n, dtype=bool)
    X = np.full((n, len(FEATURES)), np.nan)
    y = np.full(n, -1, dtype=int)                         # -1 = leaf, no label
    no_events = 0

    for i, c in enumerate(clades):
        is_leaf[i] = c.is_terminal()
        for ch in c.clades:
            j = idx[id(ch)]
            parent[j] = i
            children[i].append(j)
        X[i] = [depth_dict[id(c)], _num(c.branch_length), getattr(c, "lca_depth", np.nan),
                getattr(c, "lca_diff", np.nan), getattr(c, "overlap", np.nan),
                np.log1p(getattr(c, "n_species", np.nan)), get_confidence(c)]
        if not is_leaf[i]:
            y[i] = get_label(c)
            no_events += getattr(c, "events", None) is None

    return dict(family=family, n=n, parent=parent, children=children, is_leaf=is_leaf,
                X=X, y=y, no_events=no_events)


def load_trees(workdir, engine, parent_dict, max_families=None):
    trees, missing, failed = [], 0, 0
    files = get_trees(workdir)
    if max_families:
        files = files[:max_families]
    with Session(engine) as session:
        for path in files:
            stem = os.path.basename(path).split(".")[0]
            try:
                for k, tree in enumerate(Phylo.parse(path, "phyloxml")):
                    missing += annotate_tree(tree, session, parent_dict)
                    t = format_tree(tree, stem if k == 0 else f"{stem}_{k}")
                    if not t["is_leaf"].all():
                        trees.append(t)
            except Exception as e:                           # keep going, but say what failed
                if failed == 0:
                    traceback.print_exc()                    # full traceback for the first failure only
                failed += 1
                print(f"[skip] {path}: {type(e).__name__}: {e}")
    print(f"[trees] {len(trees)} loaded, {failed} files failed, {missing} leaves without taxid, "
          f"{sum(t['no_events'] for t in trees)} internal nodes without <events>")
    return trees


# ----------------------------------------------------------------------------------------------
# Views of a flattened tree for each model
# ----------------------------------------------------------------------------------------------
def create_HMM_view(t):
    """Internal nodes only, re-indexed (the root stays index 0 so the HMM has a root prior)."""
    keep = np.where(~t["is_leaf"])[0]
    remap = np.full(t["n"], -1, dtype=int)
    remap[keep] = np.arange(len(keep))
    par = t["parent"][keep]
    parent = np.where(par >= 0, remap[par], -1)
    children = [[remap[j] for j in t["children"][i] if remap[j] >= 0] for i in keep]
    return dict(family=t["family"], parent=parent, children=children, X=t["X"][keep], y=t["y"][keep])


def _nanagg(fn, arr):
    arr = np.asarray(arr, dtype=float)
    return fn(arr) if arr.size and not np.all(np.isnan(arr)) else np.nan


def create_LGBM_view(t):
    """One row per node: own features + parent / children / sibling features (label-free only)."""
    n, par, ch, X = t["n"], t["parent"], t["children"], t["X"]
    df = pd.DataFrame(X, columns=FEATURES)
    for k, f in enumerate(FEATURES):
        v = X[:, k]
        df[f"{f}_parent"] = np.where(par >= 0, v[np.maximum(par, 0)], np.nan)
        df[f"{f}_child_mean"] = [_nanagg(np.nanmean, v[c]) for c in ch]
        df[f"{f}_child_max"] = [_nanagg(np.nanmax, v[c]) for c in ch]
        sib = np.full(n, np.nan)
        for i in range(n):
            for c in ch[i]:
                others = [o for o in ch[i] if o != c]
                if others:
                    sib[c] = _nanagg(np.nanmean, v[others])
        df[f"{f}_sibling"] = sib

    n_leaves = t["is_leaf"].astype(int)
    for i in range(n - 1, 0, -1):                           # children before parents
        n_leaves[par[i]] += n_leaves[i]
    df["n_leaves"] = n_leaves
    df["family"], df["node"] = t["family"], np.arange(n)
    df["is_leaf"], df["y"] = t["is_leaf"], t["y"]
    return df


def gnn_view(t, mu, sd):
    """Directed graph: edge_index = parent->child, edge_index_up = child->parent."""
    import torch
    from torch_geometric.data import Data

    par = t["parent"]
    kids = np.where(par >= 0)[0]
    down = torch.tensor(np.stack([par[kids], kids]), dtype=torch.long)
    X = (t["X"] - mu) / sd
    nan = np.isnan(X)
    x = np.hstack([np.nan_to_num(X), nan.astype(float), t["is_leaf"][:, None].astype(float)])
    # "edge_index_up" contains "index", so PyG offsets it correctly when batching graphs
    return Data(x=torch.tensor(x, dtype=torch.float32), edge_index=down,
                edge_index_up=down.flip(0).contiguous(),
                y=torch.tensor(np.maximum(t["y"], 0), dtype=torch.float32),
                mask=torch.tensor(~t["is_leaf"]))


# ----------------------------------------------------------------------------------------------
# Models. Each run_* returns (p_val, p_test): P(duplication) for the internal nodes of the val /
# test trees, concatenated in tree order and preorder node order.
# ----------------------------------------------------------------------------------------------
def internal_labels(trees):
    return np.concatenate([t["y"][~t["is_leaf"]] for t in trees])


# ---- rule baseline: species overlap > 0 -> duplication ----
def run_rule(train, val, test, args):
    def pred(ts):
        ov = np.concatenate([t["X"][~t["is_leaf"], FEATURES.index("overlap")] for t in ts])
        return (np.nan_to_num(ov) > 0).astype(float)
    return pred(val), pred(test)


# ---- supervised tree-HMM (2 states, Gaussian emissions, parameters by counting) ----
def fit_hmm(hmm_trees, K=2, alpha=1.0):
    pi, A = np.full(K, alpha), np.full((K, K), alpha)
    for t in hmm_trees:
        pi[t["y"][0]] += 1                                   # root is index 0
        for i, p in enumerate(t["parent"]):
            if p >= 0:
                A[t["y"][p], t["y"][i]] += 1
    pi /= pi.sum()
    A /= A.sum(1, keepdims=True)
    X = np.vstack([t["X"] for t in hmm_trees])
    y = np.concatenate([t["y"] for t in hmm_trees])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        mu = np.array([np.nanmean(X[y == k], 0) for k in range(K)])
        var = np.array([np.nanvar(X[y == k], 0) for k in range(K)]) + 1e-4
    mu = np.nan_to_num(mu)
    return pi, A, mu, var


def log_emission(X, mu, var):
    out = np.zeros((len(X), mu.shape[0]))
    for k in range(mu.shape[0]):
        ll = -0.5 * (np.log(2 * np.pi * var[k]) + (X - mu[k]) ** 2 / var[k])
        out[:, k] = np.where(np.isnan(X), 0.0, ll).sum(1)    # missing features are skipped
    return out


def posteriors(t, pi, A, mu, var):
    """Upward-downward on one tree; returns P(state = duplication) per internal node."""
    n, K = len(t["parent"]), len(pi)
    logB = log_emission(t["X"], mu, var)
    B = np.exp(logB - logB.max(1, keepdims=True))

    beta, msg = B.copy(), np.ones((n, K))
    for i in range(n - 1, -1, -1):                           # children are done before parents
        for c in t["children"][i]:
            beta[i] *= msg[c]
        beta[i] /= beta[i].sum()
        if t["parent"][i] >= 0:
            msg[i] = A @ beta[i]

    phi, post = np.zeros((n, K)), np.zeros((n, K))
    phi[0] = pi
    for i in range(n):
        post[i] = phi[i] * beta[i]
        post[i] /= post[i].sum()
        for c in t["children"][i]:
            q = phi[i] * beta[i] / np.maximum(msg[c], 1e-300)    # everything except child c
            phi[c] = q @ A
            phi[c] /= phi[c].sum()
    return post[:, 1]


def run_hmm(train, val, test, args):
    params = fit_hmm([create_HMM_view(t) for t in train])
    pred = lambda ts: np.concatenate([posteriors(create_HMM_view(t), *params) for t in ts])
    return pred(val), pred(test)


# ---- LightGBM on the tabular view ----
def run_lgbm(train, val, test, args):
    import lightgbm as lgb

    def table(ts):
        df = pd.concat([create_LGBM_view(t) for t in ts], ignore_index=True)
        return df[~df["is_leaf"]]

    tr, va, te = table(train), table(val), table(test)
    feats = [c for c in tr.columns if c not in ("family", "node", "is_leaf", "y")]
    model = lgb.LGBMClassifier(n_estimators=2000, learning_rate=0.05, num_leaves=31,
                               subsample=0.8, subsample_freq=1, colsample_bytree=0.8,
                               random_state=args.seed, verbose=-1)
    model.fit(tr[feats], tr["y"], eval_set=[(va[feats], va["y"])], eval_metric="average_precision",
              callbacks=[lgb.early_stopping(50, verbose=False)])
    imp = pd.Series(model.booster_.feature_importance("gain"), index=feats).nlargest(10)
    print("[lgbm] top features by gain:\n" + imp.round(1).to_string())
    return model.predict_proba(va[feats])[:, 1], model.predict_proba(te[feats])[:, 1]


# ---- bidirectional GNN (top-down and bottom-up message passing with separate weights) ----
def run_gnn(train, val, test, args):
    import torch
    import torch.nn.functional as F
    from torch import nn
    from torch_geometric.loader import DataLoader
    from torch_geometric.nn import SAGEConv

    torch.manual_seed(args.seed)
    dev = torch.device("cuda" if torch.cuda.is_available() else "cpu")

    allX = np.vstack([t["X"] for t in train])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        mu, sd = np.nanmean(allX, 0), np.nanstd(allX, 0)
    mu, sd = np.nan_to_num(mu), np.where(np.nan_to_num(sd) < 1e-6, 1.0, np.nan_to_num(sd))

    mk = lambda ts, shuffle: DataLoader([gnn_view(t, mu, sd) for t in ts],
                                        batch_size=args.batch_size, shuffle=shuffle)
    dl_tr, dl_va, dl_te = mk(train, True), mk(val, False), mk(test, False)
    in_dim = len(FEATURES) * 2 + 1

    class BiTreeGNN(nn.Module):
        def __init__(self, hid, layers):
            super().__init__()
            self.inp = nn.Linear(in_dim, hid)
            self.down = nn.ModuleList(SAGEConv(hid, hid) for _ in range(layers))
            self.up = nn.ModuleList(SAGEConv(hid, hid) for _ in range(layers))
            self.out = nn.Sequential(nn.Linear(hid, hid), nn.ReLU(), nn.Linear(hid, 1))

        def forward(self, b):
            h = F.relu(self.inp(b.x))
            for d, u in zip(self.down, self.up):
                h = F.relu(h + d(h, b.edge_index) + u(h, b.edge_index_up))
                h = F.dropout(h, 0.2, self.training)
            return self.out(h).squeeze(-1)

    model = BiTreeGNN(args.hidden, args.gnn_layers).to(dev)
    opt = torch.optim.Adam(model.parameters(), lr=args.lr, weight_decay=1e-4)

    def predict(loader):
        model.eval()
        out = []
        with torch.no_grad():
            for b in loader:
                b = b.to(dev)
                out.append(torch.sigmoid(model(b))[b.mask].cpu().numpy())
        return np.concatenate(out)

    y_val = internal_labels(val)
    best, best_state, bad = -1.0, None, 0
    for epoch in range(1, args.epochs + 1):
        model.train()
        total = 0.0
        for b in dl_tr:
            b = b.to(dev)
            opt.zero_grad()
            loss = F.binary_cross_entropy_with_logits(model(b)[b.mask], b.y[b.mask])
            loss.backward()
            opt.step()
            total += loss.item()
        score = average_precision_score(y_val, predict(dl_va))
        if score > best:
            best, bad = score, 0
            best_state = {k: v.detach().clone() for k, v in model.state_dict().items()}
        else:
            bad += 1
        if epoch % 5 == 0 or bad == 0:
            print(f"[gnn] epoch {epoch:3d}  loss {total / len(dl_tr):.4f}  val AUPRC {score:.4f}")
        if bad >= args.patience:
            break
    model.load_state_dict(best_state)
    return predict(dl_va), predict(dl_te)


# ----------------------------------------------------------------------------------------------
# Evaluation and splitting
# ----------------------------------------------------------------------------------------------
def evaluate(name, y_val, p_val, y_te, p_te):
    """Threshold is chosen on the validation families (max F1) and applied to the test families."""
    prec, rec, thr = precision_recall_curve(y_val, p_val)
    f1s = 2 * prec[:-1] * rec[:-1] / np.maximum(prec[:-1] + rec[:-1], 1e-12)
    t = float(thr[np.argmax(f1s)]) if len(thr) else 0.5
    print(f"\n=== {name} ===")
    print(f"test nodes {len(y_te)}  duplication rate {y_te.mean():.3f}")
    print(f"AUPRC {average_precision_score(y_te, p_te):.4f}   "
          f"ROC-AUC {roc_auc_score(y_te, p_te):.4f}   "
          f"F1 {f1_score(y_te, p_te >= t):.4f} (threshold {t:.3f} from val)")


def read_group_map(path):
    with open(path) as fin:
        return dict(line.rstrip("\n").split("\t")[:2] for line in fin if line.strip())


def split_families(trees, test_size, val_size, seed, group_map=None):
    """Split whole trees (never nodes). With group_map, related families stay on the same side."""
    groups = np.array([group_map.get(t["family"], t["family"]) if group_map else t["family"]
                       for t in trees])
    idx = np.arange(len(trees))

    def cut(ix, size):
        gss = GroupShuffleSplit(n_splits=1, test_size=size, random_state=seed)
        a, b = next(gss.split(ix, groups=groups[ix]))
        return ix[a], ix[b]

    rest, te = cut(idx, test_size)
    tr, va = cut(rest, val_size)
    pick = lambda ix: [trees[i] for i in ix]
    return pick(tr), pick(va), pick(te)


# ----------------------------------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------------------------------
MODELS = {"rule": run_rule, "hmm": run_hmm, "lgbm": run_lgbm, "gnn": run_gnn}


def parse_args():
    p = argparse.ArgumentParser(description="Duplication/speciation node classification on TreeFam trees")
    p.add_argument("--workdir", default=WORKDIR, help="directory with the *.phyloxml.xml files")
    p.add_argument("--model", choices=list(MODELS) + ["all"], default="all")
    p.add_argument("--taxallnomy-tree", default=TAXALLNOMY_FILE)
    p.add_argument("--tax-map", default=TAX_MAP)
    p.add_argument("--db", default=DB_NAME, help="sqlite file for the taxon name -> taxid map")
    p.add_argument("--cache", default=None, help="pickle with the parsed trees (created if missing)")
    p.add_argument("--group-map", default=None,
                   help="TSV family<TAB>group (e.g. superfamily) so related families are split together")
    p.add_argument("--max-families", type=int, default=None, help="debug: only parse the first N files")
    p.add_argument("--test-size", type=float, default=0.2)
    p.add_argument("--val-size", type=float, default=0.1, help="fraction of the training families")
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--epochs", type=int, default=100)
    p.add_argument("--patience", type=int, default=15)
    p.add_argument("--hidden", type=int, default=64)
    p.add_argument("--gnn-layers", type=int, default=4)
    p.add_argument("--batch-size", type=int, default=16)
    p.add_argument("--lr", type=float, default=1e-3)
    return p.parse_args()

def load_taxonomy_tree(taxallnomy_file):
    """Read the taxallnomy tree (lines: child<TAB>parent). Returns (parent_dict, child_dict).

    parent_dict: {int taxid: int parent taxid}, the root has no entry.
    child_dict:  {int taxid: [int children]}.
    """
    if not os.path.isfile(taxallnomy_file):
        raise FileNotFoundError(f"taxallnomy file not found: {taxallnomy_file}")
    parent_dict, child_dict = {}, defaultdict(list)
    with open(taxallnomy_file) as f:
        for line in f:
            taxa = line.strip().split("\t")
            if len(taxa) == 2 and taxa[0].isdigit() and taxa[1].isdigit():
                child, parent = int(taxa[0]), int(taxa[1])
                if parent != child and parent != 0:          # skip self/zero parents (root markers)
                    parent_dict[child] = parent
                    child_dict[parent].append(child)
    return parent_dict, child_dict


def load_or_build(args):
    if args.cache and os.path.exists(args.cache):
        with open(args.cache, "rb") as fin:
            trees = pickle.load(fin)
        print(f"[cache] {len(trees)} trees read from {args.cache}")
        return trees

    parent_dict, _child_dict = load_taxonomy_tree(args.taxallnomy_tree)
    n_human = len(lineage(9606, parent_dict))               # Homo sapiens, as a sanity check
    print(f"[tax] {len(parent_dict)} taxa; lineage of taxid 9606 has {n_human} taxa"
          + ("" if n_human > 3 else "  <-- looks wrong, check the taxallnomy file format"))
    engine = open_database(args.db, args.tax_map)
    trees = load_trees(args.workdir, engine, parent_dict, args.max_families)
    if args.cache:
        with open(args.cache, "wb") as fout:
            pickle.dump(trees, fout)
    return trees


def main():
    args = parse_args()
    np.random.seed(args.seed)

    trees = load_or_build(args)
    if len(trees) < 10:
        raise SystemExit(f"only {len(trees)} usable trees: not enough to split into train/val/test")

    group_map = read_group_map(args.group_map) if args.group_map else None
    train, val, test = split_families(trees, args.test_size, args.val_size, args.seed, group_map)
    for name, ts in (("train", train), ("val", val), ("test", test)):
        y = internal_labels(ts)
        print(f"[split] {name}: {len(ts)} families, {len(y)} internal nodes, duplication rate {y.mean():.3f}")

    y_val, y_te = internal_labels(val), internal_labels(test)
    for name in (MODELS if args.model == "all" else [args.model]):
        p_val, p_te = MODELS[name](train, val, test, args)
        evaluate(name, y_val, p_val, y_te, p_te)


if __name__ == "__main__":
    main()
