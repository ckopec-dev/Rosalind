# Rosalind Problem: Construct the De Bruijn Graph of a String

## Problem Statement
Given a string Text, construct the de Bruijn graph of Text.

## Solution Approach
1. Read the input string
2. For each k-mer in the string (where k is the length of the string minus 1), extract the prefix and suffix
3. Create edges from prefix to suffix
4. Output all edges in the required format

## C Implementation

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int main() {
    char text[10000];
    int k;
    
    // Read input string
    fgets(text, sizeof(text), stdin);
    
    // Remove newline character if present
    size_t len = strlen(text);
    if (len > 0 && text[len-1] == '\n') {
        text[len-1] = '\0';
        len--;
    }
    
    // k is the length of the string minus 1
    k = len - 1;
    
    // If k is 0, there are no edges to create
    if (k <= 0) {
        return 0;
    }
    
    // Create and print edges
    for (int i = 0; i < len - k + 1; i++) {
        // Extract k-mer
        char kmer[1000];
        strncpy(kmer, text + i, k);
        kmer[k] = '\0';
        
        // Extract prefix and suffix
        char prefix[1000], suffix[1000];
        strncpy(prefix, kmer, k-1);
        prefix[k-1] = '\0';
        strncpy(suffix, kmer + 1, k-1);
        suffix[k-1] = '\0';
        
        // Print edge
        printf("%s -> %s\n", prefix, suffix);
    }
    
    return 0;
}
```

## Example

**Input:**
```
ACGT
```

**Output:**
```
AC -> CG
CG -> GT
```

## Explanation

1. The input string is "ACGT" with length 4
2. k = 4 - 1 = 3 (length of k-mers)
3. We extract all 3-mers from the string:
   - "ACG" (positions 0-2)
   - "CGT" (positions 1-3)
4. For each k-mer, we extract prefix and suffix:
   - "ACG": prefix="AC", suffix="CG"
   - "CGT": prefix="CG", suffix="GT"
5. Output the edges: AC -> CG, CG -> GT

## Time Complexity
O(n × k) where n is the length of the string and k is the k-mer length.

## Space Complexity  
O(n × k) for storing the output edges.