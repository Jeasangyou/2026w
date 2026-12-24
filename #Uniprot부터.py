#Uniprot부터
import Bio
from Bio import SeqIO
print(Bio.__version__)
import os

from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

record = SeqIO.read("CCHFV_Gp.fasta", "fasta")
print(record)





