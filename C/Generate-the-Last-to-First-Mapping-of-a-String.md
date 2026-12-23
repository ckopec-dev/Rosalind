# Rosalind Problem: Last-to-First Mapping

## Problem Understanding

The last-to-first mapping is a permutation that maps each position in a string to its corresponding position in the sorted version of the string (where each character is paired with its original position).

## Solution Approach

1. Create pairs of characters and their original indices
2. Sort these pairs by character value
3. For each original position, find where it maps to in the sorted array

## C Implementation

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// Structure to hold character and its original index
typedef struct {
    char c;
    int index;
} CharIndex;

// Comparison function for sorting
int compare(const void *a, const void *b) {
    CharIndex *ca = (CharIndex *)a;
    CharIndex *cb = (CharIndex *)b;
    
    // Sort by character first
    if (ca->c != cb->c) {
        return ca->c - cb->c;
    }
    // If characters are equal, sort by index
    return ca->index - cb->index;
}

int main() {
    char s[10000];
    
    // Read input string
    scanf("%s", s);
    
    int len = strlen(s);
    
    // Create array of character-index pairs
    CharIndex *pairs = (CharIndex *)malloc(len * sizeof(CharIndex));
    
    for (int i = 0; i < len; i++) {
        pairs[i].c = s[i];
        pairs[i].index = i;
    }
    
    // Sort the pairs
    qsort(pairs, len, sizeof(CharIndex), compare);
    
    // Create last-to-first mapping
    int *mapping = (int *)malloc(len * sizeof(int));
    
    for (int i = 0; i < len; i++) {
        // Find where original index i maps to in sorted array
        for (int j = 0; j < len; j++) {
            if (pairs[j].index == i) {
                mapping[i] = j;
                break;
            }
        }
    }
    
    // Print the mapping
    for (int i = 0; i < len; i++) {
        printf("%d ", mapping[i]);
    }
    printf("\n");
    
    // Free memory
    free(pairs);
    free(mapping);
    
    return 0;
}
```

## Example

**Input:**
```
ACGTACGT
```

**Process:**
1. Create pairs: (A,0), (C,1), (G,2), (T,3), (A,4), (C,5), (G,6), (T,7)
2. Sort by character: (A,0), (A,4), (C,1), (C,5), (G,2), (G,6), (T,3), (T,7)
3. Create mapping:
   - Position 0 maps to position 0 (A from original maps to A in sorted)
   - Position 1 maps to position 2 (C from original maps to C in sorted)
   - Position 2 maps to position 4 (G from original maps to G in sorted)
   - Position 3 maps to position 6 (T from original maps to T in sorted)
   - Position 4 maps to position 1 (A from original maps to A in sorted)
   - Position 5 maps to position 3 (C from original maps to C in sorted)
   - Position 6 maps to position 5 (G from original maps to G in sorted)
   - Position 7 maps to position 7 (T from original maps to T in sorted)

**Output:**
```
0 2 4 6 1 3 5 7
```

## Time Complexity
- O(n log n) for sorting
- O(n²) for creating the mapping
- Overall: O(n²)

## Space Complexity
- O(n) for storing pairs and mapping array