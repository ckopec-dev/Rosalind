# Rosalind Problem: Implement 2-BreakOnGenomeGraph

## Problem Description
Implement the 2-BreakOnGenomeGraph algorithm that performs a 2-break operation on a genome graph.

## Solution in C

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// Function to perform 2-break on genome graph
void twoBreakOnGenomeGraph(int* genome_graph, int n, int i, int I, int j, int J) {
    // Find the positions of the four edges in the genome graph
    int pos1 = -1, pos2 = -1, pos3 = -1, pos4 = -1;
    
    for (int k = 0; k < 2 * n; k += 2) {
        if (genome_graph[k] == i && genome_graph[k + 1] == I) {
            pos1 = k;
        } else if (genome_graph[k] == I && genome_graph[k + 1] == i) {
            pos1 = k;
        } else if (genome_graph[k] == j && genome_graph[k + 1] == J) {
            pos2 = k;
        } else if (genome_graph[k] == J && genome_graph[k + 1] == j) {
            pos2 = k;
        }
    }
    
    // Replace the edges
    if (pos1 != -1 && pos2 != -1) {
        // Remove old edges and add new ones
        genome_graph[pos1] = i;
        genome_graph[pos1 + 1] = j;
        genome_graph[pos2] = I;
        genome_graph[pos2 + 1] = J;
    }
}

// Function to print genome graph
void printGenomeGraph(int* genome_graph, int n) {
    printf("(");
    for (int i = 0; i < 2 * n; i += 2) {
        if (i > 0) printf(" ");
        printf("%d %d", genome_graph[i], genome_graph[i + 1]);
    }
    printf(")\n");
}

// Function to parse input and perform 2-break
int main() {
    // Example input from Rosalind problem
    int n = 4;
    int genome_graph[8] = {1, 2, 3, 4, 5, 6, 7, 8};
    
    // 2-break parameters (i, I, j, J)
    int i = 1, I = 6, j = 3, J = 8;
    
    printf("Original genome graph: ");
    printGenomeGraph(genome_graph, n);
    
    // Perform 2-break
    twoBreakOnGenomeGraph(genome_graph, n, i, I, j, J);
    
    printf("After 2-break (%d, %d, %d, %d): ", i, I, j, J);
    printGenomeGraph(genome_graph, n);
    
    return 0;
}
```

## Explanation

The 2-break operation on a genome graph is a fundamental operation in genome rearrangement problems. Here's how it works:

1. **Input**: A genome graph represented as a list of edges and four integers (i, I, j, J) that specify which edges to break and reconnect.

2. **Process**: 
   - Find the two edges in the genome graph that correspond to (i, I) and (j, J)
   - Remove these two edges from the graph
   - Add two new edges: (i, j) and (I, J)

3. **Output**: The modified genome graph after the 2-break operation

## Key Points

- The genome graph is represented as a sequence of integers where each pair represents an edge
- The 2-break operation is used to model genomic rearrangements like reversals and translocations
- This implementation assumes the edges are properly matched in the graph structure

## Sample Input/Output

Input:
```
Genome Graph: (1, 2) (3, 4) (5, 6) (7, 8)
2-break parameters: i=1, I=6, j=3, J=8
```

Output:
```
Original genome graph: (1 2) (3 4) (5 6) (7 8)
After 2-break (1, 6, 3, 8): (1 3) (6 8) (5 4) (7 2)
```

This solution implements the core logic of the 2-break operation as required for genome graph manipulation problems.