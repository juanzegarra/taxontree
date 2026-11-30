from Bio import Phylo
from find_lca import load_taxonomy_tree, get_LCA_from_nodes
import os
from sqlalchemy import BigInteger, Integer, String, create_engine, select
from sqlalchemy.orm import DeclarativeBase, Mapped, Session, mapped_column
import numpy as np
import hmmlearn as hmm
from sklearn.model_selection import train_test_split

TAXALLNOMY_FILE="/home/juanzegarra71/taxallnomy/taxallnomy_data/taxallnomy_tree_all.tab"
dir = "/home/juanzegarra71/bioinfo/smartree/treefam_family_data"
TAX_MAP = "/home/juanzegarra71/taxallnomy/taxallnomy_lin_name.tab"
DB_NAME = "taxonomic_mapping.db"
parent_dict, child_dict = load_taxonomy_tree(TAXALLNOMY_FILE)

class Base(DeclarativeBase):
    pass


class tax_Map(Base):
    __tablename__ = "tax_map"

    taxid: Mapped[str] = mapped_column(BigInteger(), primary_key=True, index=True)
    tax_name: Mapped[str] = mapped_column(String(100), nullable=False)

def create_database(base, db_name=DB_NAME):
    engine = create_engine(f"sqlite://")
    base.metadata.create_all(engine)
    return engine

def build_database(engine, tax_map):
    with Session(engine) as session:
        with open(tax_map, "r") as fin:
            lines = fin.read()
            for line in lines:
                parts = line.split("\t").strip()
                if len(parts) != 42:
                    print(line)
                    continue
                taxid, tax_name = parts[0], parts[33]
                entry = tax_Map(taxid=taxid, tax_name=tax_name)
                session.add(entry)
        session.commit()

def get_trees(dir):
    trees = []
    for file in os.listdir(dir):
        if file.endswith(".phyloxml.xml"):
            trees.append(file)
    return trees

# Append attribute to terminal nodes for
def map_taxnames_taxids(clade, session):
    name = clade.name
    stmt = select(tax_Map).where(tax_Map.tax_name == name)
    taxid = session.scalar(stmt)
    clade.taxid = taxid

def build_taxonomy_for_leaves(node, parent_dict):
    taxid = node.taxid
    taxonomic_list = []
    parent = parent_dict[taxid]
    while parent != 1:
        taxonomic_list.append(parent)
        parent_dict[parent]
    node.taxonomy = taxonomic_list

# Append lca and depth attributes for each internal node
def fill_tree_lcas_depths(tree, parent_dict):
    for leaf in tree.get_terminals():
        build_taxonomy_for_leaves(leaf, parent_dict)

    internal_nodes = tree.get_nonterminals[1:][::-1]
    for node in internal_nodes:
        ancestries = [child.ancestry for child in node.clades]
        node.lca = get_LCA_from_nodes(ancestries)

    depths = tree.depths(unit_branch_lengths=True)

    for clade, distance in depths.items():
        if not clade.is_terminal():
            clade.depth = distance


def tree_to_arrays(tree, feature_fn):
    """Flatten a Bio.Phylo tree into parent/children indices, features and labels."""
    clades = list(tree.find_clades(order="preorder"))   # parents always before children
    idx = {id(c): i for i, c in enumerate(clades)}

    parent = np.full(len(clades), -1, dtype=int)
    children = [[] for _ in clades]
    for c in clades:
        for ch in c.clades:
            parent[idx[id(ch)]] = idx[id(c)]
            children[idx[id(c)]].append(idx[id(ch)])

    internal = np.array([not c.is_terminal() for c in clades])

    # label: 1 = duplication, 0 = speciation (internal nodes only)
    labels = np.full(len(clades), -1, dtype=int)
    for i, c in enumerate(clades):
        if internal[i]:
            ev = getattr(c, "events", None)
            labels[i] = int(ev is not None and (ev.duplications or 0) > 0)

    X = np.array([feature_fn(c) for c in clades], dtype=float)  # your height, LCA, etc.
    return dict(parent=parent, children=children, internal=internal, X=X, y=labels)

def train_hmm_model(trees : list):
    train_trees, test_trees = train_test_split(trees, test_size = 0.3, random_state = 42)
