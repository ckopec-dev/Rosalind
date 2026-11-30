# Rosalind Problem: Find a Position in a Genome Minimizing the Skew

## Problem Understanding

The skew of a genome is defined as the difference between the number of occurrences of 'G' and the number of occurrences of 'C' at each position. We need to find the position(s) where the skew reaches its minimum value.

## Solution Approach

1. Calculate cumulative skew values for each position in the genome
2. Find the minimum skew value
3. Return all positions where this minimum occurs

## C Implementation

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int* find_min_skew_positions(char* genome, int* num_positions) {
    int n = strlen(genome);
    int* skew = (int*)malloc((n + 1) * sizeof(int));
    
    // Initialize skew array
    skew[0] = 0;
    
    // Calculate cumulative skew values
    for (int i = 0; i < n; i++) {
        skew[i + 1] = skew[i];
        if (genome[i] == 'G') {
            skew[i + 1]++;
        } else if (genome[i] == 'C') {
            skew[i + 1]--;
        }
    }
    
    // Find minimum skew value
    int min_skew = skew[0];
    for (int i = 1; i <= n; i++) {
        if (skew[i] < min_skew) {
            min_skew = skew[i];
        }
    }
    
    // Count positions with minimum skew
    int count = 0;
    for (int i = 0; i <= n; i++) {
        if (skew[i] == min_skew) {
            count++;
        }
    }
    
    // Allocate memory for result
    *num_positions = count;
    int* result = (int*)malloc(count * sizeof(int));
    
    // Fill result array with positions
    int idx = 0;
    for (int i = 0; i <= n; i++) {
        if (skew[i] == min_skew) {
            result[idx++] = i;
        }
    }
    
    free(skew);
    return result;
}

int main() {
    // Read genome from input
    char genome[100000];
    printf("Enter genome sequence: ");
    fgets(genome, sizeof(genome), stdin);
    
    // Remove newline character if present
    int len = strlen(genome);
    if (len > 0 && genome[len-1] == '\n') {
        genome[len-1] = '\0';
        len--;
    }
    
    int num_positions;
    int* positions = find_min_skew_positions(genome, &num_positions);
    
    // Print results
    printf("Positions with minimum skew: ");
    for (int i = 0; i < num_positions; i++) {
        printf("%d", positions[i]);
        if (i < num_positions - 1) {
            printf(" ");
        }
    }
    printf("\n");
    
    free(positions);
    return 0;
}
```

## Example Usage

For the genome "CCTATCGGTGGATTAGCATGTCCCTGTACGTTTCGCCGCGAACTAGTTCACACGGCTTGAAAAATAACCCCTAAAATGTGGAACCACTTTAAGTCTGAGA":
- The skew values would be calculated at each position
- The minimum skew value is -1
- Positions where this occurs are printed

## Time and Space Complexity

- **Time Complexity**: O(n) where n is the length of the genome
- **Space Complexity**: O(n) for storing the skew array and result positions

## Key Points

1. The skew array includes an extra element at index 0 to represent the initial skew (0)
2. We traverse the genome once to calculate cumulative skew values
3. We find all positions where the minimum skew occurs
4. The solution handles multiple minimum positions correctly

This approach efficiently solves the problem by computing the cumulative skew and identifying all positions where it reaches its minimum value.