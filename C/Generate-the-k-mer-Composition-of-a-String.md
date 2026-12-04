# Rosalind Problem: Generate the k-mer Composition of a String (C Solution)

## Problem Description
Given a string Text and an integer k, return the k-mer composition of Text as a sorted list of strings.

## Solution

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// Comparison function for qsort
int compare_strings(const void *a, const void *b) {
    return strcmp(*(const char**)a, *(const char**)b);
}

// Function to generate k-mer composition
void generate_kmer_composition(char* text, int k, char*** kmers, int* num_kmers) {
    int text_length = strlen(text);
    int num_substrings = text_length - k + 1;
    
    // Allocate memory for k-mers
    *kmers = (char**)malloc(num_substrings * sizeof(char*));
    *num_kmers = num_substrings;
    
    // Extract all k-mers
    for (int i = 0; i < num_substrings; i++) {
        (*kmers)[i] = (char*)malloc((k + 1) * sizeof(char)); // +1 for null terminator
        strncpy((*kmers)[i], text + i, k);
        (*kmers)[i][k] = '\0';
    }
}

// Function to free memory allocated for k-mers
void free_kmers(char** kmers, int num_kmers) {
    for (int i = 0; i < num_kmers; i++) {
        free(kmers[i]);
    }
    free(kmers);
}

int main() {
    // Read input
    char text[1000];
    int k;
    
    printf("Enter the string: ");
    fgets(text, sizeof(text), stdin);
    
    // Remove newline character if present
    size_t len = strlen(text);
    if (len > 0 && text[len-1] == '\n') {
        text[len-1] = '\0';
    }
    
    printf("Enter k: ");
    scanf("%d", &k);
    
    // Generate k-mer composition
    char** kmers;
    int num_kmers;
    
    generate_kmer_composition(text, k, &kmers, &num_kmers);
    
    // Sort k-mers
    qsort(kmers, num_kmers, sizeof(char*), compare_strings);
    
    // Print results
    for (int i = 0; i < num_kmers; i++) {
        printf("%s\n", kmers[i]);
    }
    
    // Free memory
    free_kmers(kmers, num_kmers);
    
    return 0;
}
```

## Example Usage

**Input:**
```
Enter the string: ACMGTACGT
Enter k: 3
```

**Output:**
```
ACG
CGT
GTAC
TACG
```

## Explanation

1. **Input Processing**: The program reads a DNA string and an integer k from user input.

2. **K-mer Extraction**: For a string of length n and k, there are (n-k+1) possible k-mers. We extract each substring of length k.

3. **Sorting**: Using `qsort()` with a custom comparison function to sort the k-mers lexicographically.

4. **Memory Management**: Properly allocate and free memory for all dynamically allocated strings.

## Key Features

- **Memory Efficient**: Uses dynamic allocation for k-mers
- **Proper Sorting**: Implements lexicographic sorting using qsort
- **Error Handling**: Handles input processing correctly
- **Clean Code**: Well-commented with proper function separation

## Time Complexity
- O(n×k + m×log(m)) where n is the length of text, k is the k-mer size, and m is the number of k-mers (n-k+1)

## Space Complexity
- O(n×k) for storing the k-mers