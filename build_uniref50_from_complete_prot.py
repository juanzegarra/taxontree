#!/usr/bin/env python3
# Author: Juan Zegarra
# Date: 18/12/2026
#
# Builds a FASTA database with the UniRef50 representative of every Complete
# Proteomes sequence; sequences without one are kept as singletons.
# 1. Keep one Complete Proteomes entry per UniProt accession.
# 2. Map each accession to its UniRef50 cluster.
# 3. Index the UniRef50 FASTA (byte offsets); clusters missing from it become singletons.
# 4. Write the combined FASTA (representatives + singletons).
# 5. Write one FASTA per cluster: representative first, then members by k-mer similarity.
# 6. Record cluster -> file in the table cluster_files.
#
# The source databases are only read, except for an index on
# uniref_map(uniprot_ac), created if there is none. Results go to --out.

import argparse
import ctypes
import os
import sqlite3
import sys
from itertools import groupby
from pathlib import Path

ID_MAPPING_DB = "/home/juanzegarra71/idmapping/proteome_mapping.db"
ID_MAP_TABLE = "uniref_map"
COMPLETE_PROTEOMES_DIR = "/home/juanzegarra71/proteomes_uniprot/complete_proteomes"
COMPLETE_PROTEOMES_FASTA = f"{COMPLETE_PROTEOMES_DIR}/deduplicated_renamed_all_proteomes.fasta"
COMPLETE_PROTEOMES_DB = f"{COMPLETE_PROTEOMES_DIR}/merged_base/pp_prot.db"
COMPLETE_PROTEOMES_TAB = "complete_prot_db"
UNIREF50_FASTA = "/home/juanzegarra71/uniref50/uniref50.fasta"
KMER_LIB = Path(__file__).resolve().parent / "libkmerize_seqs.so"

OUTPUT = "complete_prot_uniref50_and_unmappeds.fasta"
BATCH = 50_000


def find_column(conn, schema, table, exact, contains=None):
    """Returns the real column name, so that a wrong guess fails loudly."""
    columns = [r[1] for r in conn.execute(f'PRAGMA {schema}.table_info("{table}")')]
    for name in exact:
        for column in columns:
            if column.lower() == name:
                return column
    if contains:
        matches = [c for c in columns if contains in c.lower()]
        if len(matches) == 1:
            return matches[0]
    sys.exit(f"Cannot identify column '{exact[0]}' in {table}. Columns found: {columns}")


def ensure_index(conn, schema, table, column):
    for index in conn.execute(f'PRAGMA {schema}.index_list("{table}")').fetchall():
        info = conn.execute(f'PRAGMA {schema}.index_info("{index[1]}")').fetchall()
        if info and info[0][2] == column:
            return
    print(f"Creating index on {table}({column}); this can take a long time...")
    conn.execute(f'CREATE INDEX {schema}.idx_{table}_{column} ON "{table}"("{column}")')


def count(conn, table):
    return conn.execute(f"SELECT COUNT(*) FROM {table}").fetchone()[0]


# Step 1
def load_complete_proteins(conn):
    tab = COMPLETE_PROTEOMES_TAB
    acc = find_column(conn, "cpdb", tab, ["uniprot_ac"])
    ident = find_column(conn, "cpdb", tab, ["id"])
    offset = find_column(conn, "cpdb", tab, ["byte_offset", "offset"], "offset")
    length = find_column(conn, "cpdb", tab, ["length", "byte_length"], "len")

    conn.execute("CREATE TABLE cp (n INTEGER PRIMARY KEY, ac TEXT, "
                 "byte_offset INTEGER, length INTEGER)")
    conn.execute(f'''
        INSERT INTO cp (ac, byte_offset, length)
        SELECT "{acc}", CAST("{offset}" AS INTEGER), CAST("{length}" AS INTEGER)
        FROM cpdb."{tab}"
        WHERE rowid IN (SELECT MIN(rowid) FROM cpdb."{tab}"
                        GROUP BY COALESCE("{acc}", "{ident}"))''')
    print(f"{count(conn, 'cp')} unique Complete Proteomes entries")


# Step 2
def map_to_uniref50(conn):
    acc = find_column(conn, "idmap", ID_MAP_TABLE, ["uniprot_ac"])
    u50 = find_column(conn, "idmap", ID_MAP_TABLE, ["uniref50", "uniref50_id"])
    ensure_index(conn, "idmap", ID_MAP_TABLE, acc)

    conn.execute("CREATE TABLE mapped (n INTEGER PRIMARY KEY, uniref50 TEXT)")
    conn.execute(f'''
        INSERT INTO mapped (n, uniref50)
        SELECT cp.n, MIN(CASE WHEN m."{u50}" LIKE 'UniRef50%' THEN m."{u50}"
                              ELSE 'UniRef50_' || m."{u50}" END)
        FROM cp JOIN idmap."{ID_MAP_TABLE}" AS m ON m."{acc}" = cp.ac
        WHERE m."{u50}" IS NOT NULL AND m."{u50}" <> ''
        GROUP BY cp.n''')
    print(f"{count(conn, 'mapped')} entries have a UniRef50 ID")


# Step 3
def index_fasta(path):
    """Yields (first word of the header, byte offset, byte length)."""
    with open(path, "rb") as f:
        offset = start = 0
        ident = None
        for line in f:
            if line.startswith(b">"):
                if ident is not None:
                    yield ident, start, offset - start
                ident = line[1:].split()[0].decode()
                start = offset
            offset += len(line)
        if ident is not None:
            yield ident, start, offset - start


def index_uniref50(conn, fasta):
    conn.execute("CREATE TABLE uniref50 (id TEXT PRIMARY KEY, byte_offset INTEGER, "
                 "length INTEGER) WITHOUT ROWID")
    conn.executemany("INSERT INTO uniref50 VALUES (?, ?, ?)", index_fasta(fasta))

    lost = conn.execute("DELETE FROM mapped WHERE uniref50 NOT IN "
                        "(SELECT id FROM uniref50)").rowcount
    if lost:
        print(f"WARNING: {lost} entries point to clusters absent from the UniRef50 "
              "FASTA (different release?); they are kept as singletons")
    if not count(conn, "mapped"):
        sys.exit("No entry matches the UniRef50 FASTA. Check the IDs in uniref_map.")
    conn.execute("CREATE INDEX idx_mapped_u50 ON mapped(uniref50)")


def read_record(handle, offset, length):
    handle.seek(offset)
    data = handle.read(length)
    if not data.startswith(b">"):
        sys.exit(f"Offset {offset} of {handle.name} is not the start of a record: "
                 "the database offsets do not match this FASTA.")
    return data if data.endswith(b"\n") else data + b"\n"


# Step 4
def export_combined_fasta(conn, comp, uniref, out_dir):
    queries = [
        (uniref, "SELECT byte_offset, length FROM uniref50 WHERE id IN "
                 "(SELECT uniref50 FROM mapped) ORDER BY byte_offset"),
        (comp, "SELECT byte_offset, length FROM cp WHERE n NOT IN "
               "(SELECT n FROM mapped) ORDER BY byte_offset"),
    ]
    totals = []
    with open(out_dir / OUTPUT, "wb") as out:
        for handle, query in queries:
            n = 0
            for offset, length in conn.execute(query):
                out.write(read_record(handle, offset, length))
                n += 1
            totals.append(n)
    print(f"{totals[0]} representatives + {totals[1]} singletons written to {out_dir / OUTPUT}")


def load_kmer_library():
    if not KMER_LIB.exists():
        sys.exit(f"{KMER_LIB} not found. Compile it first:\n"
                 "gcc -O3 -std=c11 -shared -fPIC kmerize_seqs.c "
                 "-o libkmerize_seqs.so -lm -pthread")
    lib = ctypes.CDLL(str(KMER_LIB))
    lib.kmer_seqs.argtypes = [ctypes.c_char_p, ctypes.POINTER(ctypes.c_char_p),
                              ctypes.c_int, ctypes.c_int]
    lib.kmer_seqs.restype = ctypes.POINTER(ctypes.c_double)
    lib.free_doubles.argtypes = [ctypes.POINTER(ctypes.c_double)]
    lib.free_doubles.restype = None
    return lib


def sequence_of(record):
    """Drops the header and line breaks from a FASTA record."""
    return b"".join(record.partition(b"\n")[2].split())


def sort_by_similarity(lib, representative, members, threads):
    """Returns the members, most similar to the representative first."""
    n = len(members)
    if n < 2:
        return members
    seqs = (ctypes.c_char_p * n)(*(sequence_of(r) for r in members))
    n_threads = min(threads, 1 + n // 500)  # threads only pay off on big clusters
    pointer = lib.kmer_seqs(sequence_of(representative), seqs, n, n_threads)
    if not pointer:
        raise MemoryError("kmer_seqs failed")
    try:
        sims = pointer[:n]
    finally:
        lib.free_doubles(pointer)
    order = sorted(range(n), key=sims.__getitem__, reverse=True)
    return [members[i] for i in order]


# Steps 5 and 6
def write_cluster_files(conn, lib, comp, uniref, out_dir, threads):
    conn.execute("CREATE TABLE cluster_files (id_u50 TEXT PRIMARY KEY, path TEXT)")
    rows = conn.execute('''
        SELECT m.uniref50, u.byte_offset, u.length, cp.byte_offset, cp.length
        FROM mapped AS m
        JOIN uniref50 AS u ON u.id = m.uniref50
        JOIN cp ON cp.n = m.n
        ORDER BY m.uniref50''')

    batch, n_clusters, made = [], 0, set()
    for (u50, rep_offset, rep_length), group in groupby(rows, key=lambda r: r[:3]):
        representative = read_record(uniref, rep_offset, rep_length)
        members = [read_record(comp, r[3], r[4]) for r in group]

        # Subdirectories avoid millions of files in a single folder
        relative = Path("clusters") / u50[-2:] / f"{u50}.fasta"
        if relative.parent not in made:
            (out_dir / relative.parent).mkdir(parents=True, exist_ok=True)
            made.add(relative.parent)
        with open(out_dir / relative, "wb") as out:
            out.write(representative)
            out.writelines(sort_by_similarity(lib, representative, members, threads))

        batch.append((u50, str(relative)))
        n_clusters += 1
        if len(batch) >= BATCH:
            conn.executemany("INSERT INTO cluster_files VALUES (?, ?)", batch)
            batch = []
    conn.executemany("INSERT INTO cluster_files VALUES (?, ?)", batch)
    print(f"{n_clusters} cluster files written")


def main():
    parser = argparse.ArgumentParser(description="Build a UniRef50 database for Complete Proteomes")
    parser.add_argument("--out", default="uniref50_cp_db", help="output directory")
    parser.add_argument("--threads", type=int, default=os.cpu_count() or 1)
    args = parser.parse_args()

    for path in (ID_MAPPING_DB, COMPLETE_PROTEOMES_DB, COMPLETE_PROTEOMES_FASTA, UNIREF50_FASTA):
        if not os.path.isfile(path):
            sys.exit(f"File not found: {path}")
    lib = load_kmer_library()  # fail now rather than after hours of indexing

    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    work_db = out_dir / "build.db"
    work_db.unlink(missing_ok=True)  # every run starts from scratch

    conn = sqlite3.connect(work_db)
    conn.execute("ATTACH DATABASE ? AS idmap", (ID_MAPPING_DB,))
    conn.execute("ATTACH DATABASE ? AS cpdb", (COMPLETE_PROTEOMES_DB,))

    load_complete_proteins(conn)
    map_to_uniref50(conn)
    conn.commit()
    print("Indexing UniRef50 FASTA...")
    index_uniref50(conn, UNIREF50_FASTA)
    conn.commit()

    with open(COMPLETE_PROTEOMES_FASTA, "rb") as comp, open(UNIREF50_FASTA, "rb") as uniref:
        export_combined_fasta(conn, comp, uniref, out_dir)
        write_cluster_files(conn, lib, comp, uniref, out_dir, args.threads)
    conn.commit()
    conn.close()


if __name__ == "__main__":
    main()
