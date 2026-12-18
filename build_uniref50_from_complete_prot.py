# Author: Juan Zegarra
# Date: 18/12/2026
#
# This a script for building a fasta database comprising of Uniref50 representatives of each sequence of Complete Proteomes.
# Pipeline flow is ordered in the given way:
# 1. Attach database of Complete proteomes (Columns: uiniprot_ac|proteome_id|byte offset| length in bytes | taxid);
# 2. Build Uniref50 table with Uniref50_ID and byte offsets for easy sequence retrieval;
# 3. Map complete uniprot_ac of complete proteomes to its respective Uniref50 medoid, store sequences with no Uniref50;
# 4. Retrive sequences from Uniref50 fasta or from complete proteomes fasta (depending on the existence of map) for fasta DB creation.
# 5. Separate Complete Proteomes in different files for retrieval of complete clusters depending on blast hits. !PENDING TO FIND GOOD COMPRESSION FORMAT!
# 6. Build Uniref50 medoid cluster table (Columns: Medoid_ID|file of cluster).

import re
import sys
import csv
from pathlib import Path

from Bio import SeqIO
from sqlalchemy import JSON
from sqlalchemy.ext.mutable import MutableList
from sqlalchemy import Table, MetaData, BigInteger, String, create_engine, func, insert, select, text, literal
from sqlalchemy.orm import DeclarativeBase, Mapped, Session, mapped_column

ID_MAPPING_DB = "proteome_mapping.db"
UNIREF50_TAB = "uniref50_tab"
COMPLETE_PROTEOMES_FASTA = "/home/juanzegarra71/proteomes_uniprot/complete_proteomes/deduplicated_renamed_all_proteomes.fasta"
COMPLETE_PROTEOMES_DB = "/home/juanzegarra71/proteomes_uniprot/complete_proteomes/merged_base/pp_prot.db"
COMPLETE_PROTEOMES_TAB = "complete_prot_db"
ID_MAP_TABLE = "uniref_map"
SEQ_RETRIEVAL_DB = "seq_retrieval_db"
COMPLETE_PROT_TO_U50 = "complete_prot_to_uniref50"
U50_TO_MEMBERS = "u50_to_members"
UNIREF50_FASTA_PATH = "/home/juanzegarra71/uniref50/uniref50.fasta"
ENGINE = "///sqlite3"
OUTPUT="complete_prot_uniref50_and_unmappeds.fasta"

# Helper function to see if item is the last in iterator
def mark_last(iterable):
    it = iter(iterable)
    try:
        prev = next(it)
    except StopIteration:
        return  # Handles empty iterators gracefully

    for item in it:
        yield prev, False
        prev = item

    yield prev, True

class Base(DeclarativeBase):
    pass


class Uniref50Seqs(Base):
    __tablename__ = UNIREF50_TAB

    id: Mapped[str] = mapped_column(String(100), primary_key=True)
    byte_offset: Mapped[int] = mapped_column(BigInteger)  # start of the record in the FASTA
    length: Mapped[int] = mapped_column(BigInteger)       # byte length of the whole

# Map Complete Proteomes to their respectives Uniref50 medoids
# Used for building fasta DB file
class CompleteProtUnirefs50(Base):
    __tablename__ = COMPLETE_PROT_TO_U50

    id: Mapped[str] = mapped_column(String(100), primary_key=True, index=True)
    uniref50_id: Mapped[str] = mapped_column(String(100))

# Store byte location of unmapped sequences for later retrieval in Step 4
class SeqRetrieval_Tab(Base):
    __tablename__ = SEQ_RETRIEVAL_DB

    id: Mapped[str] = mapped_column(String(100), primary_key=True, index=True)
    byte_offset: Mapped[int] = mapped_column(BigInteger)  # start of the record in the FASTA
    length: Mapped[int] = mapped_column(BigInteger)       # byte length of the whole record
    file: Mapped[str] = mapped_column(String(10))

# Database mapping
class MapU50Members(Base):
    __tablebame__ = U50_TO_MEMBERS

    id_u50: Mapped[str] =  mapped_column(String(100), primary_key=True, index=True)
    list_of_members: Mapped[list[str]] = mapped_column(MutableList.as_mutable(JSON), default=list)

# Takes fasta file path and indexes every sequence to its location in disk
def index_fasta_file(fasta: str):
    fasta_path = Path(fasta)
    if fasta_path.exists() == False:
        print("Path to fasta file with Uniref50 Base non existant, check path.")
        sys.exit()
    # Check if file is not compressed
    if not ".gz" in fasta:
        with open(fasta, "rb") as f:
            offset = start = 0
            header = None
            for line in f:
                if line.startswith(b">"):
                    if header is not None:
                        yield (header, start, offset - start)
                    header = line[1:].decode("utf-8", errors="replace").rstrip()
                    start = offset
                offset += len(line)
            if header is not None:
                yield (header, start, offset - start)

# Attach Complete proteomes DB and read complete proteomes table (Step 1)
def map_COMPROT_to_UNIREF50(conn):

    conn.execute(text(f"ATTACH DATABASE {COMPLETE_PROTEOMES_DB} AS COMPLETE_PROTEOMES_DB"))

    metadata = MetaData()
    id_map = Table("uniref_map", metadata, autoload_with=conn)
    complete_proteomes = Table(COMPLETE_PROTEOMES_TAB, metadata, schema="COMPLETE_PROTEOMES_DB", autoload_with=conn)

    # Get uniref50 for every sequence in Complete Proteomes (Step 2)
    stmt = select(id_map.uniprot_ac, complete_proteomes.offset, complete_proteomes.length, id_map.uniref50, complete_proteomes.id).select_from(id_map).innerjoin(complete_proteomes, complete_proteomes.id == id_map.uniprot_ac)
    insert_stmt = insert(CompleteProtUnirefs50).from_select(['id', 'uniref50'], stmt)

    # Send unmapped sequences to final DB for metric control and later retrieval
    stmt2 = select(complete_proteomes.id, complete_proteomes.offset, complete_proteomes.length, id_map.uniprot_ac, literal("unmapped")).select_from(complete_proteomes, id_map).leftjoin(id_map, complete_proteomes.id == id_map.uniprot_ac).where(id_map.uniref50 is None)
    insert_stmt2 = insert(SeqRetrieval_Tab).from_select(['id', 'byte_offset', 'length', 'file'], stmt2)
    try:
        conn.execute(stmt)
        conn.execute(insert_stmt)
        conn.execute(stmt2)
        conn.execute(insert_stmt2)
    except Exception as e:
       print(f"[Complete Prot to Uniref50] Error building database mapping Complete Proteomes to Uniref50.{e}")

# Build ID (Step 2)
def build_indexmap_uniref50(fasta, conn, batch_size = 10000):
    columns = ["id", "byte_offset", "length"]
    indexed_fasta = index_fasta_file(fasta)
    batch = []
    for indexed_seq, islast in mark_last(indexed_fasta):
        batch.append(indexed_seq)
        if len(batch) >= batch_size or islast == True:
            list_dicts = [dict(zip(columns, unit)) for unit in batch]
            conn.execute(insert(UNIREF50_TAB, list_dicts))
            batch = []

# Build seq retrieval database by finding location
def build_uniref50_CP_fastaDB(conn):
    insert_stmt = insert(MapU50Members).from_select(["id_u50", "list_of_members"], select(CompleteProtUnirefs50.uniref50_id, func.json_group_array(CompleteProtUnirefs50.id)).group_by(CompleteProtUnirefs50.uniref50_id))
    conn.execute(insert_stmt)

    join_stmt = select(MapU50Members.id_u50, Uniref50Seqs.id, Uniref50Seqs.byte_offset, Uniref50Seqs.length, literal("uniref50")).select_from(Uniref50Seqs).inner_join(MapU50Members).where(MapU50Members.id_u50 == Uniref50Seqs.id)
    insert_stmt = insert(SeqRetrieval_Tab).from_select(["id", "byte_offset", "length", "path"], join_stmt)

    conn.execute(join_stmt)
    conn.execute(insert_stmt)

# Use the retrieval db to locate selected sequences
def export_combined_fasta(engine, out_path):
    q = select(
        SeqRetrieval_Tab.file, SeqRetrieval_Tab.byte_offset, SeqRetrieval_Tab.length
    )

    with open(COMPLETE_PROTEOMES_FASTA, "rb") as comp, open(UNIREF50_FASTA_PATH, "rb") as uniref50, \
         open(out_path, "wb") as out, Session(engine) as session:
        files = {"uniref50": uniref50, "unmaped": comp}
        n = 0
        for file, offset, length in session.execute(q).yield_per(10_000):
            f = files[file]
            f.seek(offset)
            data = f.read(length)
            if not data.endswith(b"\n"):   # last record of a file may lack a newline
                data += b"\n"
            out.write(data)
            n += 1
    print(f"{n} sequences written to {out_path}")
