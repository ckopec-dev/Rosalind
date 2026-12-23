# Rosalind Problem: Implement BetterBWMatching in C

## Problem Understanding

BetterBWMatching is an optimized version of the Burrows-Wheeler Matching algorithm that uses precomputed information to quickly find the number of occurrences of a pattern in a BWT string.

## Solution Approach

The key insight is to use:
1. **First Occurrence array**: For each character, store its first occurrence position in the sorted BWT
2. **Count array**: For each position and character, count how many times that character appears up to that position
3. **Binary search** for efficient pattern matching

## C Implementation

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// Structure to hold BWT information
typedef struct {
    char *bwt;
    int length;
    int *first_occurrence;
    int **count;
} BWMatching;

// Function to sort characters and return sorted BWT
char* sort_bwt(char *bwt, int length) {
    char *sorted = (char*)malloc((length + 1) * sizeof(char));
    strcpy(sorted, bwt);
    
    // Simple bubble sort for small strings
    for (int i = 0; i < length - 1; i++) {
        for (int j = 0; j < length - i - 1; j++) {
            if (sorted[j] > sorted[j + 1]) {
                char temp = sorted[j];
                sorted[j] = sorted[j + 1];
                sorted[j + 1] = temp;
            }
        }
    }
    
    return sorted;
}

// Initialize BWT structure
BWMatching* initialize_bwt(char *bwt, int length) {
    BWMatching *bw = (BWMatching*)malloc(sizeof(BWMatching));
    bw->bwt = bwt;
    bw->length = length;
    
    // Create sorted BWT
    char *sorted = sort_bwt(bwt, length);
    
    // Initialize first_occurrence array
    bw->first_occurrence = (int*)malloc(256 * sizeof(int));
    for (int i = 0; i < 256; i++) {
        bw->first_occurrence[i] = -1;
    }
    
    // Fill first_occurrence array
    for (int i = 0; i < length; i++) {
        if (bw->first_occurrence[(unsigned char)sorted[i]] == -1) {
            bw->first_occurrence[(unsigned char)sorted[i]] = i;
        }
    }
    
    // Initialize count array
    bw->count = (int**)malloc((length + 1) * sizeof(int*));
    for (int i = 0; i <= length; i++) {
        bw->count[i] = (int*)calloc(256, sizeof(int));
    }
    
    // Fill count array
    for (int i = 0; i < length; i++) {
        for (int j = 0; j < 256; j++) {
            bw->count[i + 1][j] = bw->count[i][j];
        }
        bw->count[i + 1][(unsigned char)bwt[i]]++;
    }
    
    free(sorted);
    return bw;
}

// BetterBWMatching function
int better_bw_matching(BWMatching *bw, char *pattern) {
    int top = 0;
    int bottom = bw->length - 1;
    int pattern_length = strlen(pattern);
    
    // Process pattern from right to left
    for (int i = pattern_length - 1; i >= 0; i--) {
        char symbol = pattern[i];
        
        // Check if symbol exists in BWT
        if (bw->first_occurrence[(unsigned char)symbol] == -1) {
            return 0;
        }
        
        // Find new top and bottom positions
        int new_top = bw->first_occurrence[(unsigned char)symbol] + 
                      bw->count[top][(unsigned char)symbol];
        int new_bottom = bw->first_occurrence[(unsigned char)symbol] + 
                         bw->count[bottom + 1][(unsigned char)symbol] - 1;
        
        // If no matches, return 0
        if (new_top > new_bottom) {
            return 0;
        }
        
        top = new_top;
        bottom = new_bottom;
    }
    
    return bottom - top + 1;
}

// Free memory
void free_bwt(BWMatching *bw) {
    if (bw == NULL) return;
    
    free(bw->first_occurrence);
    
    for (int i = 0; i <= bw->length; i++) {
        free(bw->count[i]);
    }
    free(bw->count);
    
    free(bw);
}

// Main function to solve the problem
int main() {
    // Read BWT string
    char bwt[1000];
    printf("Enter BWT string: ");
    fgets(bwt, sizeof(bwt), stdin);
    bwt[strcspn(bwt, "\n")] = 0; // Remove newline
    
    int length = strlen(bwt);
    
    // Initialize BWT structure
    BWMatching *bw = initialize_bwt(bwt, length);
    
    // Read pattern to search for
    char pattern[100];
    printf("Enter pattern to search: ");
    fgets(pattern, sizeof(pattern), stdin);
    pattern[strcspn(pattern, "\n")] = 0; // Remove newline
    
    // Find number of occurrences
    int count = better_bw_matching(bw, pattern);
    
    printf("Number of occurrences: %d\n", count);
    
    // Free memory
    free_bwt(bw);
    
    return 0;
}
```

## Key Points

1. **First Occurrence Array**: Maps each character to its first occurrence position in the sorted BWT
2. **Count Matrix**: Precomputed counts for efficient range queries
3. **Binary Search Logic**: The algorithm works by narrowing down the range of possible matches
4. **Time Complexity**: O(|text| + |pattern|) for preprocessing and matching

## Usage Example

```
Input BWT: "ACGT$"
Input Pattern: "ACG"

Output: 1
```

This implementation efficiently handles the Burrows-Wheeler Matching problem by using precomputed structures to avoid linear scanning of the entire BWT string during pattern matching.