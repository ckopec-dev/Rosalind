# Rosalind Problem: Find_a_Median_String Solution in C

## Problem Understanding

The median string problem asks us to find a k-mer (substring of length k) that minimizes the total Hamming distance to all strings in a given set of DNA strings.

## Approach

1. Generate all possible k-mers from the input strings
2. For each k-mer, calculate the total Hamming distance to all input strings
3. Return the k-mer with minimum total distance

## Solution

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>

// Function to calculate Hamming distance between two strings
int hamming_distance(char *s1, char *s2, int length) {
    int distance = 0;
    for (int i = 0; i < length; i++) {
        if (s1[i] != s2[i]) {
            distance++;
        }
    }
    return distance;
}

// Function to generate all possible k-mers from a DNA string
void generate_kmers(char *dna, int k, char **kmers, int *count) {
    *count = 0;
    int n = strlen(dna);
    
    // Generate all substrings of length k
    for (int i = 0; i <= n - k; i++) {
        kmers[*count] = (char*)malloc((k + 1) * sizeof(char));
        strncpy(kmers[*count], dna + i, k);
        kmers[*count][k] = '\0';
        (*count)++;
    }
}

// Function to generate all possible k-mers of length k using nucleotides
void generate_all_kmers(int k, char *current, int index, char **kmers, int *count) {
    if (index == k) {
        current[index] = '\0';
        kmers[*count] = (char*)malloc((k + 1) * sizeof(char));
        strcpy(kmers[*count], current);
        (*count)++;
        return;
    }
    
    char nucleotides[] = "ACGT";
    for (int i = 0; i < 4; i++) {
        current[index] = nucleotides[i];
        generate_all_kmers(k, current, index + 1, kmers, count);
    }
}

// Function to find median string
char* find_median_string(char **dna_strings, int num_strings, int k) {
    // Generate all possible k-mers of length k
    char **all_kmers = (char**)malloc(10000 * sizeof(char*));
    int total_kmers = 0;
    
    char *current = (char*)malloc((k + 1) * sizeof(char));
    generate_all_kmers(k, current, 0, all_kmers, &total_kmers);
    
    // Find the k-mer with minimum total distance
    int min_distance = INT_MAX;
    char *median_string = NULL;
    
    for (int i = 0; i < total_kmers; i++) {
        int total_dist = 0;
        
        // Calculate total distance from this k-mer to all strings
        for (int j = 0; j < num_strings; j++) {
            int n = strlen(dna_strings[j]);
            int min_hamming = INT_MAX;
            
            // Check all substrings of length k in current string
            for (int pos = 0; pos <= n - k; pos++) {
                char substring[k + 1];
                strncpy(substring, dna_strings[j] + pos, k);
                substring[k] = '\0';
                
                int dist = hamming_distance(all_kmers[i], substring, k);
                if (dist < min_hamming) {
                    min_hamming = dist;
                }
            }
            
            total_dist += min_hamming;
        }
        
        // Update minimum distance and median string
        if (total_dist < min_distance) {
            min_distance = total_dist;
            if (median_string != NULL) {
                free(median_string);
            }
            median_string = (char*)malloc((k + 1) * sizeof(char));
            strcpy(median_string, all_kmers[i]);
        }
    }
    
    // Free memory
    for (int i = 0; i < total_kmers; i++) {
        free(all_kmers[i]);
    }
    free(all_kmers);
    free(current);
    
    return median_string;
}

int main() {
    // Example input - replace with actual file reading in practice
    char *dna_strings[] = {
        "AAATTGACGCAT",
        "GACGACCAGTGA",
        "GGATAGCGATGA"
    };
    int num_strings = 3;
    int k = 3;
    
    char *result = find_median_string(dna_strings, num_strings, k);
    
    printf("Median String: %s\n", result);
    
    free(result);
    
    return 0;
}
```

## Key Features of the Solution

1. **Hamming Distance Calculation**: Computes the number of differences between two strings of equal length
2. **K-mer Generation**: Creates all possible k-length substrings using nucleotides A, C, G, T
3. **Median String Search**: Finds the k-mer that minimizes total Hamming distance to all input strings
4. **Memory Management**: Properly allocates and frees memory for dynamic strings

## Time Complexity

- O(4^k × n × m × k) where:
  - 4^k: number of possible k-mers
  - n: number of DNA strings
  - m: average length of DNA strings
  - k: length of k-mers

## Space Complexity

- O(4^k × k + n × m) for storing all k-mers and input strings

## Usage Notes

This implementation assumes a fixed k value. For larger datasets, you may need to optimize the approach by using more efficient data structures or algorithms like trie-based approaches for better performance.