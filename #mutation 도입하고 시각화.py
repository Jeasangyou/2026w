#mutation 도입하고 시각화
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np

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


def category(sequence):
    has_T_or_U = 'T' in sequence or 'U' in sequence
    if has_T_or_U:
        if 'U' in sequence:
            return "RNA"
        else:
            return "DNA"
    else:
        return "Cannot determine the type of sequence"

def Seqtotr(sequence):
    if category(sequence) == "DNA":
        table = {'T': 'U'}
        Transcript = sequence.translate(str.maketrans(table))
        #print(Transcript)
        return Transcript
    else:
        return sequence

def find_codon(AA):
    Codon_all = []
    for key, value in codon_table.items():
        if value == AA:
            #print(key)
            Codon_all.append(key)
    return Codon_all

Synonymous_dict = {}
for val in set(codon_table.values()):
  #print(val)
  Synonymous_dict[val] = find_codon(val)

def RSCU_value(codon):
    AA = codon_table[codon]
    Codon_all = Synonymous_dict[AA]
    Summation = sum(kazusa_table[i] for i in set(Codon_all))
    RSCU_value = kazusa_table[codon] / (Summation / len(Codon_all))
    return RSCU_value


def RSCU_obs(sequence):
    transcript = sequence
    if len(transcript) % 3 != 0:
        transcript = transcript[:-(len(transcript) % 3)]  # 뒤에서 1 또는 2번 염기 직전까지 남기기(진짜 코돈들만 살리기)
        #print("The transcript length is not a multiple of 3. Trimmed transcript:", transcript)
    RSCU_obs_dict = {}
    for i in range(0, len(transcript), 3):
        codon = transcript[i:i+3]
        RSCU_obs_dict["Robs"+str(i//3+1)] = RSCU_value(codon)
        print(f"Codon: {codon}, RSCU_obs: {RSCU_value(codon)}")
    return RSCU_obs_dict

def RSCU_max(sequence):
    transcript = sequence
    if len(transcript) % 3 != 0:
        transcript = transcript[:-(len(transcript) % 3)]  # 뒤에서 1 또는 2번 염기 직전까지 남기기(진짜 코돈들만 살리기)
        #print("The transcript length is not a multiple of 3. Trimmed transcript:", transcript)
    RSCU_max_dict = {}
    for i in range(0, len(transcript), 3):
        codon = transcript[i:i+3]
        AA = codon_table[codon]
        Codon_all = Synonymous_dict[AA]
        RSCU_max_dict["Rmax"+str(i//3+1)] = max(RSCU_value(c) for c in Codon_all)
    return RSCU_max_dict

#print(SeqtoPtr("TCACGACGGGGCCCCGGGCAT"))
#print(RSCU_obs("TCACGACGGGGCCCCGGGCAT"))
#print(RSCU_obs("CACGACGGGGCCCCGGGCAT"))
#print(RSCU_max("TCACGACGGGGCCCCGGGCAT"))
#print(RSCU_max("CACGACGGGGCCCCGGGCAT"))

def CAI_obs(sequence):
    transcript = sequence
    if len(transcript) % 3 != 0:
            transcript = transcript[:-(len(transcript) % 3)]  # 뒤에서 1 또는 2번 염기 직전까지 남기기(진짜 코돈들만 살리기)
            #print("The transcript length is not a multiple of 3. Trimmed transcript:", transcript)  # 뒤에서 1 또는 2번 염기 직전까지 남기기(진짜 코돈들만 살리기)
    CAI_obs = 1
    for i in range(0, len(transcript)//3):
        codon = transcript[i*3:i*3+3]
        CAI_obs *= RSCU_value(codon)
    CAI_obs_final = CAI_obs ** (1/(len(transcript)//3))
    return CAI_obs_final

def CAI_max(sequence):
    transcript = sequence
    if len(transcript) % 3 != 0:
            transcript = transcript[:-(len(transcript) % 3)]  # 뒤에서 1 또는 2번 염기 직전까지 남기기(진짜 코돈들만 살리기)
            #print("The transcript length is not a multiple of 3. Trimmed transcript:", transcript)
    CAI_max = 1
    for i in range(0, len(transcript)//3):
        codon = transcript[i*3:i*3+3]
        AA = codon_table[codon]
        Codon_all = Synonymous_dict[AA]
        max_RSCU_value = max(RSCU_value(c) for c in Codon_all)
        CAI_max *= max_RSCU_value
    CAI_max_final = CAI_max ** (1/(len(transcript)//3))
    return CAI_max_final

def CAI(sequence):
    CAI_final = CAI_obs(sequence) / CAI_max(sequence)
    return CAI_final

def RtoP(sequence):
    sequence_real = sequence[sequence.index("AUG"):]  # Start translation from the first AUG
    protein_sequence = []
    for i in range(0, len(sequence_real), 3):
        codon = sequence_real[i:i+3]
        if codon in codon_table:
            if codon_table[codon] == '*':
                break  # Stop translation at stop codon
            else:
                protein_sequence.append(codon_table[codon])
        else:
            protein_sequence.append('X')

    return "".join(protein_sequence)



import Bio
from Bio import SeqIO
#print(Bio.__version__)
import os
import random

from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

list1 = list(range(3,29))
list2 = list(range(717, 985))
list_merged = list1 + list2

M2_nt_record = SeqIO.read("M2_nt.fasta", "fasta")
M2_CDS_RNA = ""
for i in list_merged:
  if M2_nt_record.seq[i-1] == "T":
    M2_CDS_RNA += "U"
  else:
    M2_CDS_RNA += M2_nt_record.seq[i-1]

Gp_nt_record = SeqIO.read("CCHFV_Gp_nt.fasta", "fasta")
Gp_CDS_RNA = ""
for i in range(93, 5148):
  if Gp_nt_record.seq[i-1] == "T":
    Gp_CDS_RNA += "U"
  else:
    Gp_CDS_RNA += Gp_nt_record.seq[i-1]
#print("Gp CDS의 길이는 "+ str(len(Gp_CDS_RNA)))
#print(RtoP(Gp_CDS_RNA))
#print(len(RtoP(Gp_CDS_RNA)))

print(len(Gp_CDS_RNA))
print(CAI(Gp_CDS_RNA))
print(len(M2_CDS_RNA))
print(CAI(M2_CDS_RNA))

def TrpMet(CDS):
    TrpMet_index = []
    for i in range(0, len(CDS)//3 - 1):    #종결코돈에 대응하는 index가 포함되면 RtoP[i]에서 out of range 오류. 마지막 코돈은 어차피 번역 안 되니까 범위에서 제외하기
        if RtoP(CDS)[i] == "W" or RtoP(CDS)[i] == "M":
            TrpMet_index.append(i)

    return(TrpMet_index)
    #print("Trp or Met 위치: " + str(TrpMet_index))


def mutation(CDS, number, TrpMet_index):
    #변이 도입될 코돈의 index. methionine or tryptophan 있다면 제거
    index_all = list(range(0, len(CDS)//3))
    index_candidates = list(set(index_all) - set(TrpMet_index))
    mutation_index = random.sample(index_candidates, number)
    mutation_index = set(mutation_index)
    #print("mutation 개수:" + str(number))
    #print("mutation 도입될 위치:" + str(mutation_index))
    mutated_CDS = []
    for i in range(0, len(CDS)//3):
        codon = CDS[i*3:i*3+3]
        if i in mutation_index:
            #print("현재 위치:" + str(i))
            #print("현재 코돈:" + codon)
            synonymous_codons = Synonymous_dict[codon_table[codon]]
            #print(synonymous_codons)
            synonymous_codons = [x for x in synonymous_codons if x != codon]
            #print("최종 후보 집합: " + str(synonymous_codons) )
            mutated_CDS.append(random.choice(synonymous_codons))
        else:
            mutated_CDS.append(codon)
    return "".join(mutated_CDS)

def difference(seq1, seq2):
    mutation_number = 0
    mutation_location = []
    for i in range(0, len(seq1)):
        if seq1[i] == seq2[i]:
            pass
        else:
            mutation_number += 1
            print("Mutation: " + str(seq1[i]) + "to" + str(seq2[i]))
            mutation_location.append(i)
    return(mutation_number, mutation_location)

#mutated_Gp_CDS_RNA = mutation(Gp_CDS_RNA, 4)

#print(CAI(Gp_CDS_RNA))
#print(CAI(mutated_Gp_CDS_RNA))


def con_mut(CDS, mut_number):
  result_CAI = []
  result_CDS = []
  mutated_CDS = CDS
  TrpMet_index = TrpMet(CDS)
  ##TrpMetindex
  for i in range(5000):
    mutated_CDS = mutation(mutated_CDS, mut_number, TrpMet_index)
    result_CAI.append(CAI(mutated_CDS))
    result_CDS.append(mutated_CDS)
  return(result_CAI)

#x = list(range(1000))
y = con_mut(Gp_CDS_RNA, 5)
z = con_mut(M2_CDS_RNA, 5)

plt.hist(y, bins = 100, range = (0.58, 0.8), edgecolor = "black")
plt.show()

plt.hist(z, bins = 100, range = (0.58, 0.8), edgecolor = "black")
plt.show()
