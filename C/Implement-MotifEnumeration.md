# Rosalind Problem: Implement_MotifEnumeration - C Solution

## Problem Understanding

The Motif Enumeration problem asks us to find all (k,d)-motifs that appear in every DNA string from a collection of DNA strings with at most d mismatches.

## Approach

1. Generate all possible k-mers from the first DNA string
2. For each k-mer, check if it appears in all other strings with at most d mismatches
3. Return all k-mers that satisfy this condition

## C Implementation

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// Function to calculate Hamming distance between two strings
int hamming_distance(char *s1, char *s2, int len) {
    int distance = 0;
    for (int i = 0; i < len; i++) {
        if (s1[i] != s2[i]) {
            distance++;
        }
    }
    return distance;
}

// Function to generate all k-mers from a DNA string
void generate_kmers(char *dna, int k, char **kmers, int *count) {
    *count = strlen(dna) - k + 1;
    for (int i = 0; i < *count; i++) {
        kmers[i] = (char*)malloc((k + 1) * sizeof(char));
        strncpy(kmers[i], dna + i, k);
        kmers[i][k] = '\0';
    }
}

// Function to check if a k-mer appears in a DNA string with at most d mismatches
int appears_with_mismatches(char *pattern, char *dna, int k, int d) {
    int n = strlen(dna);
    for (int i = 0; i <= n - k; i++) {
        char substring[k + 1];
        strncpy(substring, dna + i, k);
        substring[k] = '\0';
        
        if (hamming_distance(pattern, substring, k) <= d) {
            return 1;
        }
    }
    return 0;
}

// Function to check if a k-mer appears in all DNA strings with at most d mismatches
int is_motif(char *pattern, char **dna_strings, int num_strings, int k, int d) {
    for (int i = 0; i < num_strings; i++) {
        if (!appears_with_mismatches(pattern, dna_strings[i], k, d)) {
            return 0;
        }
    }
    return 1;
}

// Function to generate all possible DNA strings of length k
void generate_all_kmers(char *kmer, int pos, int k, char **all_kmers, int *count) {
    if (pos == k) {
        kmer[pos] = '\0';
        all_kmers[*count] = (char*)malloc((k + 1) * sizeof(char));
        strcpy(all_kmers[*count], kmer);
        (*count)++;
        return;
    }
    
    char bases[] = {'A', 'C', 'G', 'T'};
    for (int i = 0; i < 4; i++) {
        kmer[pos] = bases[i];
        generate_all_kmers(kmer, pos + 1, k, all_kmers, count);
    }
}

// Main function to solve motif enumeration
void motif_enumeration(char **dna_strings, int num_strings, int k, int d) {
    // Generate all possible k-mers of length k
    char **all_kmers = (char**)malloc(10000 * sizeof(char*));
    int total_kmers = 0;
    
    char *temp_kmer = (char*)malloc((k + 1) * sizeof(char));
    generate_all_kmers(temp_kmer, 0, k, all_kmers, &total_kmers);
    
    // Check each k-mer against all DNA strings
    int found_count = 0;
    char **found_motifs = (char**)malloc(10000 * sizeof(char*));
    
    for (int i = 0; i < total_kmers; i++) {
        if (is_motif(all_kmers[i], dna_strings, num_strings, k, d)) {
            found_motifs[found_count] = all_kmers[i];
            found_count++;
        }
    }
    
    // Print results
    for (int i = 0; i < found_count; i++) {
        printf("%s\n", found_motifs[i]);
    }
    
    // Free memory
    for (int i = 0; i < total_kmers; i++) {
        free(all_kmers[i]);
    }
    free(all_kmers);
    free(temp_kmer);
    for (int i = 0; i < found_count; i++) {
        free(found_motifs[i]);
    }
    free(found_motifs);
}

// Alternative more efficient approach using the first string's k-mers
void motif_enumeration_efficient(char **dna_strings, int num_strings, int k, int d) {
    // Use k-mers from the first DNA string as candidates
    char **candidates = (char**)malloc(10000 * sizeof(char*));
    int candidate_count = 0;
    
    generate_kmers(dna_strings[0], k, candidates, &candidate_count);
    
    // Check each candidate against all DNA strings
    int found_count = 0;
    char **found_motifs = (char**)malloc(10000 * sizeof(char*));
    
    for (int i = 0; i < candidate_count; i++) {
        if (is_motif(candidates[i], dna_strings, num_strings, k, d)) {
            found_motifs[found_count] = candidates[i];
            found_count++;
        }
    }
    
    // Print results
    for (int i = 0; i < found_count; i++) {
        printf("%s\n", found_motifs[i]);
    }
    
    // Free memory
    for (int i = 0; i < candidate_count; i++) {
        free(candidates[i]);
    }
    free(candidates);
    for (int i = 0; i < found_count; i++) {
        free(found_motifs[i]);
    }
    free(found_motifs);
}

// Example usage
int main() {
    // Example input
    char *dna_strings[] = {
        "ATTTGGC",
        "TGCCTTA",
        "CGGTATC",
        "GAAAATT"
    };
    int num_strings = 4;
    int k = 3;
    int d = 1;
    
    printf("Motif Enumeration Results:\n");
    motif_enumeration_efficient(dna_strings, num_strings, k, d);
    
    return 0;
}
```

## Explanation

This solution implements the Motif Enumeration algorithm with two approaches:

1. **Efficient approach** (used in `motif_enumeration_efficient`):
   - Generate all k-mers from the first DNA string
   - For each k-mer, check if it appears in all other strings with at most d mismatches
   - This is more efficient than generating all possible k-mers

2. **Complete approach** (used in `motif_enumeration`):
   - Generate all possible k-mers of length k
   - Check each against all DNA strings
   - More computationally expensive but exhaustive

## Key Functions

- `hamming_distance`: Calculates the Hamming distance between two strings
- `appears_with_mismatches`: Checks if a pattern appears in a DNA string with at most d mismatches
- `is_motif`: Determines if a k-mer is a valid motif across all DNA strings
- `motif_enumeration_efficient`: Main function that solves the problem efficiently

## Time Complexity
- O(n × m × k) where n is the number of DNA strings, m is the length of each string, and k is the motif length
- Space complexity: O(k × n)

This implementation handles the core requirements of finding all (k,d)-motifs that appear in every DNA string with at most d mismatches.