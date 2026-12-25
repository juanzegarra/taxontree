#
# Author: Juan Zegarra
# Date: 12/12/26
# Script for creating a fasta file comprising of all uniref50 medoids which map to complete proteomes sequences

import sqlite3
import re
import pandas as pd

ID_MAPPING_DB = "/home/juanzegarra71/idmapping/proteome_mapping.db"
UNIREF50_FILE = "/home/juanzegarra71/uniref50/uniref50.fasta"
UNIREF50_DB = "uniref50.db"
SEQ_TO_DISK_TAB = "uniref50_disk"
