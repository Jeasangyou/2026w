#bicodon RSCU kazusa 기반으로 잘못 구함
import numpy as np
import pandas as pd

kazusa_table = {
        'UUU': 714298, 'UUC': 824692, 'UUA': 311881, 'UUG': 525688,
        'CUU': 536515, 'CUC': 796638, 'CUA': 290751, 'CUG': 1611801,
        'AUU': 650473, 'AUC': 846466, 'AUA': 304565, 'AUG': 896005,
        'GUU': 448607, 'GUC': 588138, 'GUA': 287712, 'GUG': 1143534,
        'UCU': 495699, 'UCC': 718892, 'UCA': 496448, 'UCG': 513028,
        'CCU': 713233, 'CCC': 804620, 'CCA': 688038, 'CCG': 281570,
        'ACU': 533609, 'ACC': 768147, 'ACA': 614523, 'ACG': 246105,
        'GCU': 750096, 'GCC': 1127679, 'GCA': 643471, 'GCG': 299495,
        'UAU': 885429, 'UAC': 1020595, 'CAU': 441711, 'CAC': 613713,
        'CAA': 501911, 'CAG': 1391973, 'AAU': 689701, 'AAC': 776603,
        'AAA': 993621, 'AAG': 1295568, 'UGU': 430311, 'UGC': 513028,
        'GAU': 885429, 'GAC': 1020595, 'GAA': 1177632, 'GAG': 1609975,
        'CGU': 184609, 'CGC': 423516, 'CGA': 250760, 'CGG': 464485,
        'AGU': 493429, 'AGC': 791383, 'AGA': 494682, 'AGG': 486463,
        'GGU': 437126, 'GGC': 903565, 'GGA': 669873, 'GGG': 669768,
        'UGG': 535595,
        'UAA': 40285, 'UAG': 32109, 'UGA': 63237
    }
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
def RtoPtr(sequence):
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
    real_transcript = ""
    for i in range(0, len(sequence_real), 3):
        codon = sequence_real[i:i+3]
        if codon in codon_table:
            if codon_table[codon] == '*':
                protein_sequence += '*'  # Add stop codon to the protein sequence
                real_transcript += codon
                break  # Stop translation at stop codon
            else:
                protein_sequence += codon_table[codon]
                real_transcript += codon
            #print(protein_sequence)
        else:
            protein_sequence += 'X'
            real_transcript += codon
            #2-letter, 1-letter remnants

    return protein_sequence, real_transcript

def category(sequence):
    has_T_or_U = 'T' in sequence or 'U' in sequence
    if has_T_or_U:
        if 'U' in sequence:
            return "RNA"
        else:
            return "DNA"
    else:
        return "Cannot determine the type of sequence"



def SeqtoPtr(sequence):
    if category(sequence) == "DNA":
        table = {'T': 'A', 'A': 'U', 'C': 'G', 'G': 'C'}
        Transcript = sequence.translate(str.maketrans(table))[::-1]
        print(Transcript)
        return RtoPtr(Transcript)
    elif category(sequence) == "RNA":
        return RtoPtr(sequence)
    else:
        return category(sequence)


print(sum(kazusa_table.values()))

def find_codon(AA):
    Codon_all = []
    for key, value in codon_table.items():
        if value == AA:
            #print(key)
            Codon_all.append(key)
    return Codon_all

bicodon_freq = np.zeros((64, 64))

for i in range(64):
    for j in range(64):
        codon1 = list(codon_table.keys())[i]
        codon2 = list(codon_table.keys())[j]
        #bicodon = codon1 + codon2
        bicodon_freq[i][j] =  (kazusa_table[codon1] * kazusa_table[codon2])/(sum(kazusa_table.values()))**2
        print(f"Bicodon: {codon1}{codon2}, Frequency: {bicodon_freq[i][j]}")


def RSCU_value(bicodon):
    codon1 = bicodon[:3]
    codon2 = bicodon[3:]
    AA1 = codon_table[codon1]
    AA2 = codon_table[codon2]
    synonymous_codons1 = find_codon(AA1)
    synonymous_codons2 = find_codon(AA2)
    freq_sum = 0
    for codon1_syn in synonymous_codons1:
      for codon2_syn in synonymous_codons2:
        freq_sum += bicodon_freq[list(codon_table.keys()).index(codon1_syn)][list(codon_table.keys()).index(codon2_syn)]
    RSCU = bicodon_freq[list(codon_table.keys()).index(codon1)][list(codon_table.keys()).index(codon2)] / (freq_sum/len(synonymous_codons1)*len(synonymous_codons2))
    return RSCU

print("RSCU_value('AAUCCG'):", RSCU_value("AAUCCG"))
