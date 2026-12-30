#RSCU, CAI 계산을 위한 코드
## 종결 코돈의 RSCU는 존재하는가? 일단 존재한다고 간주하고 종결 코돈 간 같은 아미노산으로 취급해보자
#UUU 714298  UCU 618711  UAU 495699  UGU 430311
#UUC 824692  UCC 718892  UAC 622407  UGC 513028
#UUA  311881  UCA 496448  UAA   40285  UGA   63237
#UUG 525688  UCG  179419  UAG   32109  UGG 535595

#CUU 536515  CCU 713233  CAU 441711  CGU   184609
#CUC 796638  CCC 804620  CAC 613713  CGC   423516
#CUA  290751  CCA 688038  CAA 501911  CGA  250760
#CUG 1611801  CCG  281570  CAG 1391973  CGG  464485

#AUU 650473  ACU 533609  AAU 689701  AGU 493429
#AUC 846466  ACC 768147  AAC 776603  AGC 791383
#AUA  304565  ACA 614523  AAA 993621  AGA 494682
#AUG 896005  ACG  246105  AAG 1295568  AGG 486463

#GUU 448607  GCU 750096  GAU 885429 GGU 437126
#GUC 588138  GCC 1127679  GAC 1020595  GGC 903565
#GUA  287712  GCA 643471  GAA 1177632  GGA 669873
#GUG 1143534  GCG  299495  GAG 1609975  GGG 669768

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
        table = {'T': 'U', 'A': 'U', 'C': 'G', 'G': 'C'}
        Transcript = sequence.translate(str.maketrans(table))[::-1]
        #print(Transcript)
        return RtoPtr(Transcript)
    elif category(sequence) == "RNA":
        return RtoPtr(sequence)
    else:
        return category(sequence)

def find_codon(AA):
    Codon_all = []
    for key, value in codon_table.items():
        if value == AA:
            #print(key)
            Codon_all.append(key)
    return Codon_all

def RSCU_value(codon):
    AA = codon_table[codon]
    Codon_all = find_codon(AA)
    Summation = sum(kazusa_table[i] for i in Codon_all)
    RSCU_value = kazusa_table[codon] / (Summation / len(Codon_all))
    return RSCU_value


def RSCU_obs(sequence):
    transcript = SeqtoPtr(sequence)[1]
    AA_sequence = SeqtoPtr(sequence)[0]
    if len(transcript) % 3 != 0:
        transcript = transcript[:-(len(transcript) % 3)]  # 뒤에서 1 또는 2번 염기 직전까지 남기기(진짜 코돈들만 살리기)
        print("The transcript length is not a multiple of 3. Trimmed transcript:", transcript)
    RSCU_obs_dict = {}
    for i in range(0, len(transcript), 3):
        codon = transcript[i:i+3]
        if codon in kazusa_table:
            RSCU_obs_dict["Robs"+str(i//3+1)] = RSCU_value(codon)
            print(f"Codon: {codon}, RSCU_obs: {RSCU_value(codon)}")
    return RSCU_obs_dict

def RSCU_max(sequence):
    transcript = SeqtoPtr(sequence)[1]
    AA_sequence = SeqtoPtr(sequence)[0]
    if len(transcript) % 3 != 0:
        transcript = transcript[:-(len(transcript) % 3)]  # 뒤에서 1 또는 2번 염기 직전까지 남기기(진짜 코돈들만 살리기)
        print("The transcript length is not a multiple of 3. Trimmed transcript:", transcript)
    RSCU_max_dict = {}
    for i in range(0, len(transcript), 3):
        codon = transcript[i:i+3]
        if codon in kazusa_table:
            AA = codon_table[codon]
            Codon_all = find_codon(AA)
            RSCU_max_dict["Rmax"+str(i//3+1)] = max(RSCU_value(c) for c in Codon_all)
    return RSCU_max_dict

#print(SeqtoPtr("TCACGACGGGGCCCCGGGCAT"))
#print(RSCU_obs("TCACGACGGGGCCCCGGGCAT"))
print(RSCU_obs("CACGACGGGGCCCCGGGCAT"))
#print(RSCU_max("TCACGACGGGGCCCCGGGCAT"))
print(RSCU_max("CACGACGGGGCCCCGGGCAT"))

def CAI_obs(sequence):
    transcript = SeqtoPtr(sequence)[1]
    if len(transcript) % 3 != 0:
            transcript = transcript[:-(len(transcript) % 3)]  # 뒤에서 1 또는 2번 염기 직전까지 남기기(진짜 코돈들만 살리기)
            print("The transcript length is not a multiple of 3. Trimmed transcript:", transcript)  # 뒤에서 1 또는 2번 염기 직전까지 남기기(진짜 코돈들만 살리기)
    CAI_obs = 1
    for i in range(0, len(transcript)//3):
        codon = transcript[i*3:i*3+3]
        CAI_obs *= RSCU_value(codon)
    CAI_obs_final = CAI_obs ** (1/(len(transcript)//3))
    return CAI_obs_final

def CAI_max(sequence):
    transcript = SeqtoPtr(sequence)[1]
    if len(transcript) % 3 != 0:
            transcript = transcript[:-(len(transcript) % 3)]  # 뒤에서 1 또는 2번 염기 직전까지 남기기(진짜 코돈들만 살리기)
            print("The transcript length is not a multiple of 3. Trimmed transcript:", transcript)
    CAI_max = 1
    for i in range(0, len(transcript)//3):
        codon = transcript[i*3:i*3+3]
        AA = codon_table[codon]
        Codon_all = find_codon(AA)
        max_RSCU_value = max(RSCU_value(c) for c in Codon_all)
        CAI_max *= max_RSCU_value
    CAI_max_final = CAI_max ** (1/(len(transcript)//3))
    return CAI_max_final

def CAI(sequence):
    CAI_final = CAI_obs(sequence) / CAI_max(sequence)
    return CAI_final


#print(CAI("AUGAGUCUUCUAACCGAGGUCGAAACGCCUAUCAGAAACGAAUGGGGGUGCAGAUGCAACGAUUCAAGUGAUCCUCUUGUUGUUGCCGCAAGUAUCAUUGGGAUUUUGCACUUGAUAUUGUGGAUUCUUGAUCGCCUUUUUUUCAAAUGCAUUUAUCGUCUCUUUAAACACGGUCUGAAAAGAGGGCCUUCUACGGAAGGAGUACCAGAGUCUAUGAGGGAAGAAUAUCGAGAGGAACAGCAGAAUGCUGUGGAUGCUGACGAUGGUCAUUUUGUCAGCAUAGAGCUAGAGUAA"))
#print(CAI("AUGAGUCUUCUAACCGAGGUCGAAACGCCUAUCAGAAACGAAUGGGGGUGCAGAUGCAACGAUUCUAGUGAUCCUCUAGUUGUGGCCGCAAGUAUCAUUGGGAUUUUGCACUUGAUAUUGUGGAUUCUUGAUCGCCUUUUUUUCAAAUGCAUUUAUCGUCUCUUUAAACACGGUCUGAAAAGAGGGCCUUCUACGGAAGGAGUACCAGAGUCAAUGAGGGAAGAAUAUCGAGAGGAACAGCAGAAUGCUGUGGAUGCUGACGAUGGUCAUUUUGUCAGCAUAGAGCUAGAGUAA"))
