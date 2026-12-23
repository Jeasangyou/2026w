import Bio
from Bio import SeqIO
print(Bio.__version__)
import os

def RtoP(sequence):
    sequence_real = sequence[sequence.index("AUG"):]  # Start translation from the first AUG
    codon_table = {
        'UUU': 'F', 'UUC': 'F', 'UUA': 'L', 'UUG': 'L',
        'CUU': 'L', 'CUC': 'L', 'CUA': 'L', 'CUG': 'L',
        'AUU': 'I', 'AUC': 'I', 'AUA': 'I', 'AUG': 'M',
        'GUU': 'V', 'GUC': 'V', 'GUA': 'V', 'GUG': 'V',
        'UCU': 'S', 'UCC': 'S', 'UCA': 'S', 'UCG': 'S',
        'CCU': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
        'ACU': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
        'GCU': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
        'UAU': 'Y', 'UAC': 'Y', 'CAU': 'H', 'CAC': 'H',
        'CAA': 'Q', 'CAG': 'Q', 'AAU': 'N', 'AAC': 'N',
        'AAA': 'K', 'AAG': 'K', 'UGU': 'C', 'UGC': 'C',
        'GAU': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
        'CGU': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
        'AGU': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R',
        'GGU': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G',
        'UGG': 'W',
        'UAA': '*', 'UAG': '*', 'UGA': '*'
    }

    protein_sequence = ""
    for i in range(0, len(sequence_real), 3):
        codon = sequence_real[i:i+3]
        if codon in codon_table:
            if codon_table[codon] == '*':
                break  # Stop translation at stop codon
            else:
                protein_sequence += codon_table[codon]
            #print(protein_sequence)
        else:
            protein_sequence += 'X'
            #print(protein_sequence)

    return protein_sequence

def category(sequence):
    has_T_or_U = 'T' in sequence or 'U' in sequence
    if has_T_or_U:
        if 'U' in sequence:
            return "RNA"
        else:
            return "DNA"
    else:
        return "Cannot determine the type of sequence"



def SeqtoP(sequence):
    if category(sequence) == "DNA":
        table = {'T': 'A', 'A': 'U', 'C': 'G', 'G': 'C'}
        Transcript = sequence.translate(str.maketrans(table))[::-1]
        print(Transcript)
        return RtoP(Transcript)
    elif category(sequence) == "RNA":
        return RtoP(sequence)
    else:
        return category(sequence)


from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

dummy = SeqRecord(
    Seq("ATGACCATGATTACGGATTCACTGGCCGTCGTTTTACAACGTCGTGACTGGGAAAACCCTGGCGTTACCCAACTTAATCGCCTTGCAGCACATCCCCCTTTCGCCAGCTGGCGTAATAGCGAAGAGGCCCGCACCGATCGCCCTTCCCAACAGTTGCGCAGCCTGAATGGCGAATGGTAA"),
    id="demo_gene", description="dummy CDS for tutorial")

SeqIO.write(dummy, "lacz.fasta", "fasta")

def Fasta_to_P(fasta_file):
    record = SeqIO.read(fasta_file, "fasta")
    #print(record)
    new_sequence = SeqtoP(str(record.seq))
    SeqIO.write(SeqRecord(Seq(new_sequence), id=record.id, description=record.description), "output.fasta", "fasta")
    return new_sequence

print(Fasta_to_P("lacz.fasta"))


