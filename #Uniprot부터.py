#Uniprot부터
import Bio
from Bio import SeqIO
print(Bio.__version__)
import os
import random

from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

Gp_record = SeqIO.read("CCHFV_Gp.fasta", "fasta")
print("Gp sequence: "+ Gp_record.seq)

M2_record = SeqIO.read("Influenza_M2.fasta", "fasta")
print("M2 sequence: "+ M2_record.seq)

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
        else:
            protein_sequence += 'X'

    return protein_sequence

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

def find_codon(AA):
    Codon_all = []
    for key, value in codon_table.items():
        if value == AA:
            #print(key)
            Codon_all.append(key)
    return Codon_all

def find_syn_codon(codon): ##임의의 코돈을 어떤 synonymous codon으로
    Codon_all = []
    for key, value in codon_table.items():
        if value == codon_table[codon]:
            Codon_all.append(key)
    return Codon_all[random.randint(0, len(Codon_all)-1)]

print(find_syn_codon("UUG"))

def AAtosyn(AAseq):    ## 임의의 AA 서열을 어떤 synonymous RNA sequence로
    random_synonymous = ""
    for i in range(0, len(AAseq)):
        AA = AAseq[i]
        random_synonymous += find_syn_codon(find_codon(AA)[0])
    return random_synonymous

def CDStoransyn(seq):     ##임의의 CDS 서열을 어떤 synonymous RNA sequence로
    random_synonymous = ""
    for i in range(0, len(seq), 3):
        codon = seq[i:i+3]
        random_synonymous += find_syn_codon(find_codon(codon_table[codon])[0])
    return random_synonymous


print(AAtosyn(M2_record.seq))
print(CDStoransyn(AAtosyn(M2_record.seq)))


#CDS는 항상 3의 배수임
def mutation(CDS, number):
    TrpMet_index = []
    print(len(CDS))
    for i in range(0, len(CDS)//3 - 1):
        if RtoP(CDS)[i] == "W" or RtoP(CDS)[i] == "M":
            TrpMet_index.append(i)
    print("Trp or Met 위치: " + str(TrpMet_index))
    #변이 도입될 코돈의 index. methionine or tryptophan 있다면 제거
    index_all = list(range(0, len(CDS)//3))
    index_candidates = list(set(index_all) - set(TrpMet_index))
    mutation_index = random.sample(index_candidates, number)
    print("mutation 개수:" + str(number))
    print("mutation 도입될 위치:" + str(mutation_index))
    mutated_CDS = ""
    for i in range(0, len(CDS)//3):
        if i in mutation_index:
            codon = CDS[i*3:i*3+3]
            print("현재 위치:" + str(i))
            print("현재 코돈:" + codon)
            synonymous_codons = find_codon(codon_table[codon])  ##remove 함수는 none을 반환하므로 .remove를 다른 변수에 할당할 수 없다
            print(synonymous_codons)
            synonymous_codons.remove(codon)
            print("최종 후보 집합: " + str(synonymous_codons) )
            mutated_CDS += random.choice(synonymous_codons)
        else:
            codon = CDS[i*3:i*3+3]
            mutated_CDS += codon
    return mutated_CDS



#print("Mutated_Sequence:" + mutation(CDStoransyn(AAtoransyn(M2_record.seq)), 5))
#print("Mutated_Sequence:" + mutation(CDStoransyn(AAtosyn(M2_record.seq)), 5))

base_sequence = AAtosyn(M2_record.seq)

print("Mutated_Sequence: " + mutation(AAtosyn(M2_record.seq), 5))


def difference(seq1, seq2):
    mutation_number = 0
    mutation_location = []
    mutation_location_AA = []
    for i in range(0, len(seq1)):
        if seq1[i] == seq2[i]:
            pass
        else:
            mutation_number += 1
            print("Mutation: " + str(seq1[i]) + "to" + str(seq2[i]))
            mutation_location.append(i)
            mutation_location_AA.append(i//3)
    return(mutation_number, mutation_location, mutation_location_AA)

print(difference(base_sequence, mutation(base_sequence, 5)))


print(M2_record.seq)





