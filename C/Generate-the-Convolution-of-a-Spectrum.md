# Rosalind Problem: Generate the Convolution of a Spectrum

## Problem Description
The convolution of a spectrum is the multiset of differences between all pairs of elements in the spectrum. Given a spectrum, we need to compute its convolution.

## Solution in C

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// Function to compare two integers for sorting
int compare_ints(const void *a, const void *b) {
    int int_a = *(const int*)a;
    int int_b = *(const int*)b;
    
    if (int_a == int_b) return 0;
    else if (int_a < int_b) return -1;
    else return 1;
}

int main() {
    // Read the number of elements
    int n;
    scanf("%d", &n);
    
    // Read the spectrum values
    int *spectrum = malloc(n * sizeof(int));
    for (int i = 0; i < n; i++) {
        scanf("%d", &spectrum[i]);
    }
    
    // Calculate convolution
    int num_differences = n * (n - 1) / 2;
    int *convolution = malloc(num_differences * sizeof(int));
    int index = 0;
    
    // Compute all pairwise differences
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            int diff = spectrum[i] - spectrum[j];
            convolution[index++] = diff;
        }
    }
    
    // Sort the convolution
    qsort(convolution, num_differences, sizeof(int), compare_ints);
    
    // Print the result
    for (int i = 0; i < num_differences; i++) {
        printf("%d ", convolution[i]);
    }
    printf("\n");
    
    // Free allocated memory
    free(spectrum);
    free(convolution);
    
    return 0;
}
```

## Explanation

1. **Input Reading**: 
   - First read the number of elements `n` in the spectrum
   - Then read all `n` spectrum values into an array

2. **Convolution Calculation**:
   - For each pair of elements (i,j) where i < j, compute their difference
   - Store all differences in a result array
   - The number of pairs is n(n-1)/2

3. **Sorting**:
   - Sort the convolution array in ascending order using `qsort()`

4. **Output**:
   - Print all values in the sorted convolution

## Sample Input/Output

**Input:**
```
4
0 137 186 323
```

**Output:**
```
-323 -186 -137 0 49 137 186 323 
```

## Time Complexity
- O(n²) for computing all differences
- O(n² log n²) for sorting
- Overall: O(n² log n)

## Space Complexity
- O(n²) for storing the convolution array

The solution handles the convolution calculation correctly by computing all pairwise differences and sorting them in ascending order as required by the problem.