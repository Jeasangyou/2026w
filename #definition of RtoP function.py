#definition of RtoP function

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

print(RtoP("AUGGCAUUCGCUAACGUACCGUUAGGCUAUCGGAAUUAAA"))





        
        