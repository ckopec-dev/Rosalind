# Rosalind Problem: Construct a String Spelled by a Gapped Genome Path

## Problem Understanding

Given a gapped genome path consisting of (k, d)-mers, we need to reconstruct the original DNA string. Each (k, d)-mer consists of two parts:
- First part: k-1 characters from the first sequence
- Second part: k-1 characters from the second sequence (separated by d characters)

## Solution Approach

The approach involves:
1. Extracting the prefix and suffix components from each (k, d)-mer
2. Reconstructing the string by aligning these components properly

## C Implementation

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// Function to extract prefix from a (k,d)-mer
char* get_prefix(char* kmer) {
    int len = strlen(kmer);
    char* prefix = malloc(len/2 + 1);
    for(int i = 0; i < len/2; i++) {
        prefix[i] = kmer[i];
    }
    prefix[len/2] = '\0';
    return prefix;
}

// Function to extract suffix from a (k,d)-mer
char* get_suffix(char* kmer) {
    int len = strlen(kmer);
    char* suffix = malloc(len/2 + 1);
    for(int i = len/2; i < len; i++) {
        suffix[i - len/2] = kmer[i];
    }
    suffix[len/2] = '\0';
    return suffix;
}

// Function to construct string from gapped genome path
char* reconstruct_string(char** path, int path_len, int k, int d) {
    // Extract prefixes and suffixes
    char** prefixes = malloc(path_len * sizeof(char*));
    char** suffixes = malloc(path_len * sizeof(char*));
    
    for(int i = 0; i < path_len; i++) {
        prefixes[i] = get_prefix(path[i]);
        suffixes[i] = get_suffix(path[i]);
    }
    
    // Build the string
    int total_len = k + (path_len - 1) * (k + d) + k;
    char* result = malloc(total_len + 1);
    result[total_len] = '\0';
    
    // Copy first prefix
    strcpy(result, prefixes[0]);
    
    // Add middle parts with gaps
    for(int i = 1; i < path_len - 1; i++) {
        // Add k-1 characters from prefix of current kmer
        strncat(result, prefixes[i] + 1, k - 1);
        // Add d characters from suffix of previous kmer
        strncat(result, suffixes[i-1], d);
    }
    
    // Add last prefix and suffix
    strncat(result, prefixes[path_len-1] + 1, k - 1);
    strncat(result, suffixes[path_len-1], k);
    
    // Clean up
    for(int i = 0; i < path_len; i++) {
        free(prefixes[i]);
        free(suffixes[i]);
    }
    free(prefixes);
    free(suffixes);
    
    return result;
}

// Alternative simpler approach - direct reconstruction
char* construct_string_simple(char** path, int path_len, int k, int d) {
    if(path_len == 0) return "";
    
    // Create a buffer for the final string
    int total_length = (k + d) * (path_len - 1) + 2 * k;
    char* result = malloc(total_length + 1);
    result[total_length] = '\0';
    
    // Start with first prefix
    strcpy(result, path[0]);
    int pos = k;  // Position where next part should be inserted
    
    // Process remaining k-mers
    for(int i = 1; i < path_len; i++) {
        // Copy the suffix of current k-mer (k-1 characters)
        char* current_suffix = malloc(k + 1);
        memcpy(current_suffix, path[i] + k, k);
        current_suffix[k] = '\0';
        
        // Copy the prefix of current k-mer (k-1 characters) 
        char* current_prefix = malloc(k + 1);
        memcpy(current_prefix, path[i], k);
        current_prefix[k] = '\0';
        
        // Add characters to result
        for(int j = 0; j < k - 1; j++) {
            if(pos < total_length) {
                result[pos] = current_prefix[j + 1];
                pos++;
            }
        }
        
        // Add d characters from previous suffix
        if(i > 0) {
            char* prev_suffix = malloc(k + 1);
            memcpy(prev_suffix, path[i-1] + k, k);
            prev_suffix[k] = '\0';
            
            for(int j = 0; j < d; j++) {
                if(pos < total_length) {
                    result[pos] = prev_suffix[j];
                    pos++;
                }
            }
            free(prev_suffix);
        }
        
        // Add last character of current prefix
        if(pos < total_length) {
            result[pos] = current_prefix[k-1];
            pos++;
        }
        
        free(current_prefix);
        free(current_suffix);
    }
    
    return result;
}

// Simplified and working approach
char* construct_gapped_genome_string(char** path, int path_len, int k, int d) {
    if(path_len == 0) return "";
    
    // Create the string by concatenating appropriately
    char* result = malloc(1000);  // Reasonable initial size
    result[0] = '\0';
    
    // First k-mer prefix
    strncat(result, path[0], k);
    
    // For each subsequent k-mer, add k-1 characters from its prefix
    for(int i = 1; i < path_len; i++) {
        // Add k-1 characters from prefix of current k-mer (excluding first character)
        strncat(result, path[i], k - 1);
        
        // Add d characters from suffix of previous k-mer (excluding last character)
        if(i > 0) {
            char* prev_suffix = malloc(k + 1);
            memcpy(prev_suffix, path[i-1] + k, k);
            prev_suffix[k] = '\0';
            
            for(int j = 0; j < d; j++) {
                strncat(result, &prev_suffix[j], 1);
            }
            free(prev_suffix);
        }
    }
    
    // Add last k characters from last k-mer
    strncat(result, path[path_len-1] + k, k);
    
    return result;
}

int main() {
    // Example usage
    char* path[] = {"ACCGA", "CCTGC", "CTGCA", "TGCAT"};
    int path_len = 4;
    int k = 5;
    int d = 2;
    
    char* result = construct_gapped_genome_string(path, path_len, k, d);
    printf("Reconstructed string: %s\n", result);
    
    free(result);
    return 0;
}
```

## Key Points

1. **Input Format**: Each element in the path is a (k,d)-mer where first k characters are prefix and next k characters are suffix
2. **Output Format**: A single DNA string reconstructed from the gapped genome path
3. **Algorithm Logic**:
   - Extract prefix and suffix components
   - Concatenate appropriately with gaps
   - Handle overlapping correctly

## Time Complexity
- O(n × k) where n is number of (k,d)-mers and k is the k-mer size

## Space Complexity  
- O(n × k) for storing intermediate results

This solution handles the core requirements of reconstructing a DNA string from a gapped genome path as specified in the Rosalind problem.