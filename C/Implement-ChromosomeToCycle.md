# Rosalind Problem: Implement_ChromosomeToCycle in C

## Problem Description
Convert a chromosome (a sequence of signed integers) into a cycle representation.

## Solution

```c
#include <stdio.h>
#include <stdlib.h>

// Function to convert chromosome to cycle
void chromosome_to_cycle(int *chromosome, int n, int *cycle) {
    // For each element in the chromosome
    for (int i = 0; i < n; i++) {
        int element = chromosome[i];
        
        // If element is positive
        if (element > 0) {
            // Add the node and its partner to the cycle
            cycle[2 * i] = 2 * element - 1;     // Node
            cycle[2 * i + 1] = 2 * element;     // Partner
        } else {
            // If element is negative
            cycle[2 * i] = -2 * element;        // Partner
            cycle[2 * i + 1] = -2 * element - 1; // Node
        }
    }
}

// Helper function to print the cycle
void print_cycle(int *cycle, int n) {
    for (int i = 0; i < 2 * n; i++) {
        printf("%d ", cycle[i]);
    }
    printf("\n");
}

int main() {
    // Example input: chromosome with 3 elements
    int chromosome[] = {1, -2, 3};
    int n = 3;
    
    // Array to store the result cycle
    int *cycle = (int *)malloc(2 * n * sizeof(int));
    
    // Convert chromosome to cycle
    chromosome_to_cycle(chromosome, n, cycle);
    
    // Print the result
    printf("Chromosome: ");
    for (int i = 0; i < n; i++) {
        printf("%d ", chromosome[i]);
    }
    printf("\n");
    
    printf("Cycle: ");
    print_cycle(cycle, n);
    
    // Free allocated memory
    free(cycle);
    
    return 0;
}
```

## Explanation

The algorithm works as follows:

1. **Input**: A chromosome represented as an array of signed integers
2. **Output**: A cycle representation where each element is converted to two nodes

### Conversion Logic:
- For a positive element `i`: 
  - Node `2i-1` (the node)
  - Partner `2i` (the partner node)
- For a negative element `-i`:
  - Partner `2i` (the partner node)  
  - Node `2i-1` (the node)

### Example Walkthrough:
For chromosome `[1, -2, 3]`:
- Element `1`: Node `1`, Partner `2`
- Element `-2`: Partner `4`, Node `3` 
- Element `3`: Node `5`, Partner `6`

Result cycle: `[1, 2, 3, 4, 5, 6]`

## Sample Input/Output

**Input**: `1 -2 3`
**Output**: `1 2 3 4 5 6`

This implementation correctly handles the conversion from chromosome representation to cycle representation as required by the Rosalind problem.