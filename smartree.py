from Bio import SeqIO, Phylo
import sklearn
from find_lca import load_taxonomy_tree, build_taxonomy_for_leafs, get_LCA_from_nodes
import os
from sqlalchemy import BigInteger, Integer, String, create_engine, func, insert, literal, select, text, union_all
from sqlalchemy.orm import DeclarativeBase, Mapped, Session, mapped_column


dir =  ""
TAX_MAP = ""
DB_NAME = "taxonomic_mapping.db"

class Base(DeclarativeBase):
    pass


class tax_Map(Base):
    __tablename__ = "tax_map"

    taxid: Mapped[str] = mapped_column(BigInteger(), primary_key=True, index=True)
    tax_name: Mapped[str] = mapped_column(String(100), nullable=False)

def create_database(base, db_name=DB_NAME):
    engine = create_engine(f"sqlite:///{db_name}")
    base.metadata.create_all(engine)
    return engine

def build_database(engine, tax_map):
    with Session(engine) as session:
        for taxid, tax_name in tax_map.items():
            entry = tax_Map(taxid=taxid, tax_name=tax_name)
            session.add(entry)
        session.commit()

def get_trees(dir):
    trees = []
    for file in os.listdir(dir):
        if file.endswith(".phyloxml.xml"):
            trees.append(file)
    return trees

def get_training_vector(tree):
   vector = []

def map_taxnames_taxids(clade, taxonomic_mapping):


def train_hmm_model(trees : list, vectors : list):
