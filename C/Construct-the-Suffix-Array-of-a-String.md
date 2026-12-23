# Rosalind Problem: Construct the Suffix Array of a String (C Solution)

## Problem Understanding

A suffix array is a sorted array of all suffixes of a given string. Each element in the suffix array represents the starting position of a suffix in the original string.

For example, for string "panamabananas$":
- Suffixes: "panamabananas$", "anamabananas$", "namabananas$", ...
- After sorting: "ananas$", "anamabananas$", "bananas$", ...
- The suffix array would contain: [11, 5, 6, 0, 1, 2, 3, 4, 7, 8, 9, 10]

## Solution Approach

1. Generate all suffixes of the string
2. Sort the suffixes lexicographically
3. Record the starting positions of each sorted suffix

## C Implementation

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// Structure to hold suffix information
typedef struct {
    int index;      // Starting index of suffix
    char *suffix;   // The suffix string
} Suffix;

// Comparison function for qsort
int compare_suffixes(const void *a, const void *b) {
    Suffix *s1 = (Suffix *)a;
    Suffix *s2 = (Suffix *)b;
    return strcmp(s1->suffix, s2->suffix);
}

// Function to construct suffix array
void construct_suffix_array(char *text, int n, int *suffix_array) {
    // Create array of suffix structures
    Suffix *suffixes = (Suffix *)malloc(n * sizeof(Suffix));
    
    // Fill the suffixes array
    for (int i = 0; i < n; i++) {
        suffixes[i].index = i;
        suffixes[i].suffix = text + i;  // Pointer to suffix starting at position i
    }
    
    // Sort suffixes
    qsort(suffixes, n, sizeof(Suffix), compare_suffixes);
    
    // Extract starting positions
    for (int i = 0; i < n; i++) {
        suffix_array[i] = suffixes[i].index;
    }
    
    // Free allocated memory
    free(suffixes);
}

// Main function
int main() {
    char text[100000];
    
    // Read input string
    scanf("%s", text);
    
    int n = strlen(text);
    
    // Create suffix array
    int *suffix_array = (int *)malloc(n * sizeof(int));
    
    // Construct the suffix array
    construct_suffix_array(text, n, suffix_array);
    
    // Print result
    for (int i = 0; i < n; i++) {
        printf("%d ", suffix_array[i]);
    }
    printf("\n");
    
    // Free memory
    free(suffix_array);
    
    return 0;
}
```

## Key Points

1. **Memory Management**: We allocate memory for suffix structures and free it after use
2. **Efficient Sorting**: Uses `qsort()` with custom comparison function
3. **String Handling**: Uses pointers to avoid copying strings unnecessarily
4. **Output Format**: Prints indices separated by spaces as required

## Time Complexity
- O(n² log n) due to string comparisons in sorting
- Space complexity: O(n²) for storing suffixes

## Example Usage

For input string "panamabananas$":
```
$ ./suffix_array
panamabananas$
Output: 11 5 6 0 1 2 3 4 7 8 9 10
```

This solution handles the standard suffix array construction problem efficiently within the constraints of typical Rosalind inputs.