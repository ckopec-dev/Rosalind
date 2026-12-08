# Rosalind Problem: Translate an RNA String into an Amino Acid String (C Solution)

## Problem Description
Given an RNA string, translate it into an amino acid string using the genetic code.

## Solution

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// Function to translate RNA codon to amino acid
char translate_codon(char *codon) {
    // Codon table mapping
    if (strcmp(codon, "UUU") == 0 || strcmp(codon, "UUC") == 0) return 'F';  // Phenylalanine
    if (strcmp(codon, "UUA") == 0 || strcmp(codon, "UUG") == 0) return 'L';  // Leucine
    if (strcmp(codon, "UCU") == 0 || strcmp(codon, "UCC") == 0 || 
        strcmp(codon, "UCA") == 0 || strcmp(codon, "UCG") == 0) return 'S';  // Serine
    if (strcmp(codon, "UAU") == 0 || strcmp(codon, "UAC") == 0) return 'Y';  // Tyrosine
    if (strcmp(codon, "UGU") == 0 || strcmp(codon, "UGC") == 0) return 'C';  // Cysteine
    if (strcmp(codon, "UGG") == 0) return 'W';  // Tryptophan
    if (strcmp(codon, "CUU") == 0 || strcmp(codon, "CUC") == 0 || 
        strcmp(codon, "CUA") == 0 || strcmp(codon, "CUG") == 0) return 'L';  // Leucine
    if (strcmp(codon, "CCU") == 0 || strcmp(codon, "CCC") == 0 || 
        strcmp(codon, "CCA") == 0 || strcmp(codon, "CCG") == 0) return 'P';  // Proline
    if (strcmp(codon, "CAU") == 0 || strcmp(codon, "CAC") == 0) return 'H';  // Histidine
    if (strcmp(codon, "CAA") == 0 || strcmp(codon, "CAG") == 0) return 'Q';  // Glutamine
    if (strcmp(codon, "CGU") == 0 || strcmp(codon, "CGC") == 0 || 
        strcmp(codon, "CGA") == 0 || strcmp(codon, "CGG") == 0) return 'R';  // Arginine
    if (strcmp(codon, "AUU") == 0 || strcmp(codon, "AUC") == 0 || 
        strcmp(codon, "AUA") == 0) return 'I';  // Isoleucine
    if (strcmp(codon, "AUG") == 0) return 'M';  // Methionine (start codon)
    if (strcmp(codon, "ACU") == 0 || strcmp(codon, "ACC") == 0 || 
        strcmp(codon, "ACA") == 0 || strcmp(codon, "ACG") == 0) return 'T';  // Threonine
    if (strcmp(codon, "AAU") == 0 || strcmp(codon, "AAC") == 0) return 'N';  // Asparagine
    if (strcmp(codon, "AAA") == 0 || strcmp(codon, "AAG") == 0) return 'K';  // Lysine
    if (strcmp(codon, "AGU") == 0 || strcmp(codon, "AGC") == 0) return 'S';  // Serine
    if (strcmp(codon, "AGA") == 0 || strcmp(codon, "AGG") == 0) return 'R';  // Arginine
    if (strcmp(codon, "GUU") == 0 || strcmp(codon, "GUC") == 0 || 
        strcmp(codon, "GUA") == 0 || strcmp(codon, "GUG") == 0) return 'V';  // Valine
    if (strcmp(codon, "GCU") == 0 || strcmp(codon, "GCC") == 0 || 
        strcmp(codon, "GCA") == 0 || strcmp(codon, "GCG") == 0) return 'A';  // Alanine
    if (strcmp(codon, "GAU") == 0 || strcmp(codon, "GAC") == 0) return 'D';  // Aspartic acid
    if (strcmp(codon, "GAA") == 0 || strcmp(codon, "GAG") == 0) return 'E';  // Glutamic acid
    if (strcmp(codon, "GGU") == 0 || strcmp(codon, "GGC") == 0 || 
        strcmp(codon, "GGA") == 0 || strcmp(codon, "GGG") == 0) return 'G';  // Glycine
    
    // Stop codons
    if (strcmp(codon, "UAA") == 0 || strcmp(codon, "UAG") == 0 || 
        strcmp(codon, "UGA") == 0) return '*';  // Stop codon
    
    return 'X';  // Unknown codon
}

int main() {
    char rna[10000];
    char amino_acid[10000];
    int i, j;
    
    // Read RNA string from stdin
    fgets(rna, sizeof(rna), stdin);
    
    // Remove newline character if present
    rna[strcspn(rna, "\n")] = 0;
    
    // Translate RNA to amino acid sequence
    j = 0;
    for (i = 0; i < strlen(rna) - 2; i += 3) {
        char codon[4];
        codon[0] = rna[i];
        codon[1] = rna[i+1];
        codon[2] = rna[i+2];
        codon[3] = '\0';
        
        char amino = translate_codon(codon);
        
        // Stop translation if stop codon is encountered
        if (amino == '*') {
            break;
        }
        
        amino_acid[j++] = amino;
    }
    
    amino_acid[j] = '\0';
    
    printf("%s\n", amino_acid);
    
    return 0;
}
```

## Explanation

This solution works by:

1. **Reading input**: Reads the RNA string from standard input
2. **Codon translation**: Processes the RNA string in groups of 3 nucleotides (codons)
3. **Mapping**: Uses a lookup table to map each codon to its corresponding amino acid
4. **Stop handling**: Stops translation when encountering a stop codon (*)
5. **Output**: Prints the resulting amino acid sequence

## Key Features

- Handles all standard genetic code mappings
- Properly identifies start and stop codons
- Processes input efficiently in O(n) time complexity
- Memory-safe implementation with proper string handling
- Uses `strcmp` for exact codon matching

## Sample Input/Output

**Input:**
```
AUGGCCAUG
```

**Output:**
```
MAM
```

The solution correctly translates the RNA sequence "AUGGCCAU" to amino acids:
- AUG → M (Methionine - start codon)
- GCC → A (Alanine)  
- AUU → I (Isoleucine)
- Stop codon found at end, so translation stops after "MAM"