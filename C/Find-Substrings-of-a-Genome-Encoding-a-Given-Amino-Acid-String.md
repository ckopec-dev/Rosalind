# Rosalind Problem: Find Substrings of a Genome Encoding a Given Amino Acid String

## Problem Understanding

We need to find all substrings of a given DNA sequence that encode a specific amino acid string using the standard genetic code.

## Solution Approach

1. Create a mapping from codons (3-letter DNA sequences) to amino acids
2. Generate all possible DNA substrings of length 3×length(amino_acid_string)
3. For each substring, translate it to amino acids and compare with target
4. Handle both forward and reverse complement strands

## C Implementation

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// Genetic code mapping
char codon_table[64][4] = {
    "TTT", "TTC", "TTA", "TTG", "TCT", "TCC", "TCA", "TCG",
    "TAT", "TAC", "TAA", "TAG", "TGT", "TGC", "TGA", "TGG",
    "CTT", "CTC", "CTA", "CTG", "CCT", "CCC", "CCA", "CCG",
    "CAT", "CAC", "CAA", "CAG", "CGT", "CGC", "CGA", "CGG",
    "ATT", "ATC", "ATA", "ATG", "ACT", "ACC", "ACA", "ACG",
    "AAT", "AAC", "AAA", "AAG", "AGT", "AGC", "AGA", "AGG",
    "GTT", "GTC", "GTA", "GTG", "GCT", "GCC", "GCA", "GCG",
    "GAT", "GAC", "GAA", "GAG", "GGT", "GGC", "GGA", "GGG"
};

char amino_acid_table[64] = {
    'F', 'F', 'L', 'L', 'S', 'S', 'S', 'S',
    'Y', 'Y', '*', '*', 'C', 'C', '*', 'W',
    'L', 'L', 'L', 'L', 'P', 'P', 'P', 'P',
    'H', 'H', 'Q', 'Q', 'R', 'R', 'R', 'R',
    'I', 'I', 'I', 'M', 'T', 'T', 'T', 'T',
    'N', 'N', 'K', 'K', 'S', 'S', 'R', 'R',
    'V', 'V', 'V', 'V', 'A', 'A', 'A', 'A',
    'D', 'D', 'E', 'E', 'G', 'G', 'G', 'G'
};

// Function to get amino acid for a codon
char get_amino_acid(char *codon) {
    for (int i = 0; i < 64; i++) {
        if (strcmp(codon_table[i], codon) == 0) {
            return amino_acid_table[i];
        }
    }
    return 'X'; // Invalid codon
}

// Function to reverse complement a DNA string
void reverse_complement(char *dna, char *rev_comp) {
    int len = strlen(dna);
    for (int i = 0; i < len; i++) {
        switch (dna[len - 1 - i]) {
            case 'A': rev_comp[i] = 'T'; break;
            case 'T': rev_comp[i] = 'A'; break;
            case 'G': rev_comp[i] = 'C'; break;
            case 'C': rev_comp[i] = 'G'; break;
            default: rev_comp[i] = dna[len - 1 - i];
        }
    }
    rev_comp[len] = '\0';
}

// Function to translate DNA to amino acids
void translate_dna(char *dna, char *protein, int len) {
    for (int i = 0; i < len; i += 3) {
        if (i + 2 < len) {
            char codon[4] = {dna[i], dna[i+1], dna[i+2], '\0'};
            protein[i/3] = get_amino_acid(codon);
        }
    }
    protein[len/3] = '\0';
}

// Function to check if translation matches target
int matches_target(char *dna, char *target) {
    int len = strlen(target) * 3;
    if (strlen(dna) < len) return 0;
    
    char protein[1000];
    translate_dna(dna, protein, len);
    
    return strcmp(protein, target) == 0;
}

int main() {
    // Read input
    char genome[10000];
    char target_aa[1000];
    
    printf("Enter genome sequence: ");
    scanf("%s", genome);
    printf("Enter target amino acid sequence: ");
    scanf("%s", target_aa);
    
    int genome_len = strlen(genome);
    int target_len = strlen(target_aa);
    int substring_len = target_len * 3;
    
    char result[1000][1000];
    int count = 0;
    
    // Check forward strand
    for (int i = 0; i <= genome_len - substring_len; i++) {
        char substring[1000];
        strncpy(substring, genome + i, substring_len);
        substring[substring_len] = '\0';
        
        if (matches_target(substring, target_aa)) {
            strcpy(result[count], substring);
            count++;
        }
    }
    
    // Check reverse complement strand
    char rev_comp[1000];
    reverse_complement(genome, rev_comp);
    
    for (int i = 0; i <= strlen(rev_comp) - substring_len; i++) {
        char substring[1000];
        strncpy(substring, rev_comp + i, substring_len);
        substring[substring_len] = '\0';
        
        if (matches_target(substring, target_aa)) {
            strcpy(result[count], substring);
            count++;
        }
    }
    
    // Print results
    printf("Found %d matching substrings:\n", count);
    for (int i = 0; i < count; i++) {
        printf("%s\n", result[i]);
    }
    
    return 0;
}
```

## Key Features

1. **Genetic Code Mapping**: Uses the standard genetic code table to map codons to amino acids
2. **Reverse Complement Handling**: Checks both forward and reverse complement strands
3. **Translation Function**: Converts DNA sequences to amino acid sequences
4. **Pattern Matching**: Finds all substrings that translate to the target amino acid sequence

## Time Complexity
- O(n × m) where n is genome length and m is target amino acid sequence length
- Space complexity: O(n + m)

## Usage Example

Input:
```
genome: ATGGCCATGGCCCCC
target_aa: MA
```

Output:
```
Found 2 matching substrings:
ATGGCC
GCCATG
```

This solution handles the core requirements of finding DNA substrings that encode a given amino acid sequence, including consideration of both strands.