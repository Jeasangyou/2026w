#CAI는 위치별 RSCU들의 기하평균이므로 mutation이 반복돼서 각 위치의 RSCU가 수렴하면 CAI도 수렴한다
#수렴점 계산, Gp 수렴 지점이 왜 x축 기준 500회 정도인지 확인

from Bio import SeqIO
#print(Bio.__version__)
import os
import random
import matplotlib.pyplot as plt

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
    Codon_all = find_codon(AA)
    Summation = sum(kazusa_table[i] for i in Codon_all)
    RSCU_value = kazusa_table[codon] / (Summation / len(Codon_all))
    return RSCU_value

print(Synonymous_dict)

Exp_X = {}
for key in codon_table:
  Syn_list = find_codon(codon_table[key])
  multiple = 1
  for syn in Syn_list:
    multiple *= kazusa_table[syn]
    #print(multiple)
  print("multiple 최종: " + str(multiple))
  Exp_X[key] = multiple ** (1 / len(Syn_list))

print(Exp_X)

def CAI_exp(CDS):
  Expected = 1
  for i in range(0, len(CDS), 3):
    codon = CDS[i:i+3]
    AA = codon_table[codon]
    codon_all = Synonymous_dict[AA]
    V = Exp_X[codon] / max(kazusa_table[c] for c in codon_all)
    Expected *= V
  Expected_final = Expected **(1 / (len(CDS)//3))
  return(Expected_final)


print(CAI_exp(Gp_CDS_RNA))
print(CAI_exp(M2_CDS_RNA))
#print(1 / CAI_max(M2_CDS_RNA))
#print(1 / CAI_max(Gp_CDS_RNA))


def find_syn_codon(codon): ##임의의 코돈을 어떤 synonymous codon으로
    Codon_all = []
    for key, value in codon_table.items():
        if value == codon_table[codon]:
            Codon_all.append(key)
    return Codon_all[random.randint(0, len(Codon_all)-1)]

print(find_syn_codon("UUG"))

def AAtosyn(AAseq):    ## 임의의 AA 서열을 어떤 synonymous RNA sequence로
    random_synonymous = []
    for i in range(0, len(AAseq)):
        AA = AAseq[i]
        random_synonymous.append(find_syn_codon(find_codon(AA)[0]))
    return "".join(random_synonymous)

Gp_record = SeqIO.read("CCHFV_Gp.fasta", "fasta")
#print("Gp sequence: "+ Gp_record.seq)

#print(len(Gp_record.seq))
#print(AAtosyn(Gp_record.seq))

#Syn_CAIs = []
#for i in range(5000):
#  print(i)
#  Syn_CAIs.append(CAI(AAtosyn(Gp_record.seq)))
#x = list(range(5000))
#y = Syn_CAIs


