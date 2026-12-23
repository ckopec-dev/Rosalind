# Rosalind Problem: Construct the Partial Suffix Array of a String

## Problem Description
Given a string `s` and an integer `k`, we need to construct a partial suffix array that contains only the entries where the suffix index is divisible by `k`.

## Solution in C

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// Structure to store suffix information
typedef struct {
    int index;
    char *suffix;
} Suffix;

// Comparison function for sorting suffixes
int compare_suffixes(const void *a, const void *b) {
    Suffix *s1 = (Suffix *)a;
    Suffix *s2 = (Suffix *)b;
    return strcmp(s1->suffix, s2->suffix);
}

int main() {
    char s[10000];
    int k;
    
    // Read input
    printf("Enter the string: ");
    scanf("%s", s);
    printf("Enter k: ");
    scanf("%d", &k);
    
    int n = strlen(s);
    
    // Create array of suffixes with their original indices
    Suffix *suffixes = (Suffix *)malloc(n * sizeof(Suffix));
    
    // Generate all suffixes
    for (int i = 0; i < n; i++) {
        suffixes[i].index = i;
        suffixes[i].suffix = (char *)malloc((n - i + 1) * sizeof(char));
        strcpy(suffixes[i].suffix, s + i);
    }
    
    // Sort suffixes lexicographically
    qsort(suffixes, n, sizeof(Suffix), compare_suffixes);
    
    // Print partial suffix array (indices where index % k == 0)
    printf("Partial Suffix Array:\n");
    for (int i = 0; i < n; i++) {
        if (suffixes[i].index % k == 0) {
            printf("%d %d\n", suffixes[i].index, i);
        }
    }
    
    // Free allocated memory
    for (int i = 0; i < n; i++) {
        free(suffixes[i].suffix);
    }
    free(suffixes);
    
    return 0;
}
```

## Explanation

1. **Input Reading**: The program reads the input string `s` and integer `k`.

2. **Suffix Generation**: For each position in the string, we create a suffix starting from that position.

3. **Sorting**: We sort all suffixes lexicographically using `qsort()` with our custom comparison function.

4. **Partial Array Construction**: We output entries where the original suffix index is divisible by `k`.

5. **Memory Management**: Properly allocate and free memory for suffix strings.

## Example

For input string "PANAMABANANA$" and k=3:
- The program will generate all suffixes
- Sort them lexicographically  
- Output entries where the original index % 3 == 0

## Time Complexity
- O(n² log n) for generating and sorting suffixes
- O(n) for constructing partial array
- Overall: O(n² log n)

## Space Complexity
- O(n²) for storing all suffixes

Note: For very large inputs, a more efficient approach using suffix arrays or suffix trees would be preferred, but this solution works well for the typical Rosalind problem constraints.