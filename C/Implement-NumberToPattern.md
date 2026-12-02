# Rosalind Problem: Implement NumberToPattern

## Problem Description
The NumberToPattern problem asks us to convert a number into its corresponding DNA pattern of a given length. Given a number `index` and a pattern length `k`, we need to find the k-mer that would be at position `index` in the lexicographically ordered list of all possible k-mers.

## Solution Approach
We can solve this by treating the problem as a base-4 number system conversion, where:
- 0 → 'A'
- 1 → 'C' 
- 2 → 'G'
- 3 → 'T'

We repeatedly divide the index by 4 and use the remainder to determine each nucleotide from right to left.

## C Implementation

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

char* NumberToPattern(int index, int k) {
    // Allocate memory for the result string
    char* pattern = (char*)malloc((k + 1) * sizeof(char));
    pattern[k] = '\0';  // Null terminate the string
    
    // Convert number to pattern
    for (int i = k - 1; i >= 0; i--) {
        int remainder = index % 4;
        switch (remainder) {
            case 0:
                pattern[i] = 'A';
                break;
            case 1:
                pattern[i] = 'C';
                break;
            case 2:
                pattern[i] = 'G';
                break;
            case 3:
                pattern[i] = 'T';
                break;
        }
        index = index / 4;
    }
    
    return pattern;
}

int main() {
    // Example usage
    int index = 11;
    int k = 3;
    
    char* result = NumberToPattern(index, k);
    printf("Number %d with k=%d corresponds to pattern: %s\n", index, k, result);
    
    free(result);
    
    // Additional test cases
    printf("Testing more cases:\n");
    printf("index=0, k=3: %s\n", NumberToPattern(0, 3));
    printf("index=4, k=3: %s\n", NumberToPattern(4, 3));
    printf("index=11, k=3: %s\n", NumberToPattern(11, 3));
    printf("index=255, k=4: %s\n", NumberToPattern(255, 4));
    
    return 0;
}
```

## How it works

1. **Memory Allocation**: We allocate memory for the result string of length `k` plus one for the null terminator.

2. **Conversion Process**: Starting from the rightmost position (least significant digit):
   - Calculate remainder when dividing index by 4
   - Map remainder to nucleotide: 0→'A', 1→'C', 2→'G', 3→'T'
   - Divide index by 4 for next iteration
   - Continue until all positions are filled

3. **Example Walkthrough** (index=11, k=3):
   - i=2: 11%4 = 3 → 'T', index = 11/4 = 2
   - i=1: 2%4 = 2 → 'G', index = 2/4 = 0  
   - i=0: 0%4 = 0 → 'A'
   - Result: "AGT"

## Time and Space Complexity
- **Time Complexity**: O(k) where k is the pattern length
- **Space Complexity**: O(k) for storing the result string

## Sample Output
```
Number 11 with k=3 corresponds to pattern: AGT
Testing more cases:
index=0, k=3: AAA
index=4, k=3: ACA
index=11, k=3: AGT
index=255, k=4: TTTT
```