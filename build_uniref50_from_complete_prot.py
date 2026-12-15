import re
import sys
import csv
from pathlib import Path

from Bio import SeqIO
from sqlalchemy import JSON
from sqlalchemy.ext.mutable import MutableList
from sqlalchemy import Table, MetaData, BigInteger, String, create_engine, func, insert, select
from sqlalchemy.orm import DeclarativeBase, Mapped, Session, mapped_column

ID_MAPPING_DB = "proteome_mapping.db"
UNIREF50_TAB = "uniref50_tab"
TAXONOMY_DB = "taxonomy"        # Table that maps each sequence in Complete Proteomes DB into their taxonomy, only being used for the first column with every Complete Prot ID
ID_MAP_TABLE = "uniref_map"
COMPLETE_PROT_TO_U50 = "complete_prot_to_uniref50"
U50_TO_MEMBERS = "u50_to_members"
UNIREF50_FASTA_PATH = "/home/juanzegarra71/uniref50/uniref50.fasta"
ENGINE = "///sqlite3"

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
class CompleteProtUnirefs50(Base):
    __tablename__ = COMPLETE_PROT_TO_U50

    id_complete: Mapped[str] = mapped_column(String(100), primary_key=True, index=True)
    id_uniref: Mapped[str] = mapped_column(String(100))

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

def map_COMPROT_to_UNIREF50(session, engine, metadata):
    id_map = Table("uniref_map", metadata, autoload_with=engine)
    taxonomy = Table("taxonomy", metadata, autoload_with=engine)

    # Get uniref50 for every sequence in Complete Proteomes
    stmt = select(id_map.uniprot_ac, id_map.uniref50, taxonomy.uniprot_ac).select_from(id_map).innerjoin(taxonomy, taxonomy.uniprot_ac == id_map.uniprot_ac)
    insert_stmt = insert(CompleteProtUnirefs50).from_select(['id_complete', 'id_uniref'], stmt)

    # Create a DB for unmapped sequences for metric control
    stmt2 = select(taxonomy.uniprot_ac, id_map.uniprot_ac,id_map.uniref50).select_from(taxonomy, id_map).leftjoin(id_map, taxonomy.uniprot_ac == id_map.uniprot_ac).where(id_map.uniref50 is None)

    with engine.connect() as conn, open("unmapped_ids.txt", "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, delimiter="\t")  # Use "\t" for TSV, "," for CSV, or "|"

        # Stream results from the database instead of loading everything into RAM
        result = conn.execution_options(stream_results=True).execute(stmt2)

        # Write column headers
        writer.writerow(result.keys())

        # Write rows in batches
        for partition in result.partitions(1000):
            writer.writerows(partition)
        print("Sequences missing Uniref50 ID written to unmapped_ids.txt")
    try:
        conn.execute(stmt)
        conn.execut(insert_stmt)
    except Exception as e:
       print("[Complete Prot to Uniref50] Error building database mapping Complete Proteomes to Uniref50.")

def build_indexmap_uniref50(fasta, conn, batch_size = 10000):
    columns = ["id", "byte_offset", "length"]
    indexed_fasta = index_fasta_file(fasta)
    batch = []
    for indexed_seq, islast in mark_last(indexed_fasta):
        batch.append(indexed_seq)
        if len(batch) >= batch_size or islast == True:
            list_dicts = [dict(zip(columns, unit)) for unit in batch]
            conn.execute(insert(UNIREF50_TAB, list_dicts))


def disk_map_uniref50(conn, batch_size, outfile="uniref50_from_complete_proteomes.fasta"):
