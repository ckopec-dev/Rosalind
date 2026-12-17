# Rosalind Problem: Implement ColoredEdges

## Problem Description
The colored edges of a genome are the edges that connect the adjacent genes in the genome's adjacency list representation.

Given a genome represented as a collection of synteny blocks, we need to compute the colored edges of the genome.

## Solution Approach
1. Parse the genome into cycles
2. For each cycle, determine the colored edges
3. Return all colored edges as pairs

## C Implementation

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// Function to parse a string and extract integers
int* parse_genome(char* input, int* size) {
    int* genome = malloc(1000 * sizeof(int));
    int count = 0;
    
    char* token = strtok(input, " ");
    while (token != NULL) {
        genome[count++] = atoi(token);
        token = strtok(NULL, " ");
    }
    
    *size = count;
    return genome;
}

// Function to compute colored edges
void colored_edges(int* genome, int size, int** edges, int* edge_count) {
    // For a circular genome, we need to add the last element to the first for pairing
    // Each pair of consecutive elements forms an edge
    
    *edge_count = 0;
    
    // Process each pair of adjacent elements (circular)
    for (int i = 0; i < size; i++) {
        int u, v;
        
        if (i == size - 1) {
            // Last element connects back to first
            u = genome[i];
            v = genome[0];
        } else {
            u = genome[i];
            v = genome[i + 1];
        }
        
        // Convert to colored edges format: (u, v) where u and v are the nodes
        // For signed permutations, we need to handle the orientation
        if (u > 0) {
            edges[(*edge_count)++] = (int[]){2 * u - 1, 2 * u};
        } else {
            edges[(*edge_count)++] = (int[]){2 * (-u), 2 * (-u) - 1};
        }
        
        if (v > 0) {
            edges[(*edge_count)++] = (int[]){2 * v - 1, 2 * v};
        } else {
            edges[(*edge_count)++] = (int[]){2 * (-v), 2 * (-v) - 1};
        }
    }
}

// More accurate approach for genome with cycles
void colored_edges_correct(int* genome, int size, int** edges, int* edge_count) {
    *edge_count = 0;
    
    // For each element in the genome
    for (int i = 0; i < size; i++) {
        int node1, node2;
        
        if (genome[i] > 0) {
            // Positive element: add (2*genome[i]-1, 2*genome[i])
            node1 = 2 * genome[i] - 1;
            node2 = 2 * genome[i];
        } else {
            // Negative element: add (2*(-genome[i]), 2*(-genome[i])-1)
            node1 = 2 * (-genome[i]);
            node2 = 2 * (-genome[i]) - 1;
        }
        
        edges[(*edge_count)++] = (int[]){node1, node2};
    }
}

// Main function to solve the problem
void implement_colored_edges(char* input) {
    int size;
    int* genome = parse_genome(input, &size);
    
    // Allocate memory for edges
    int** edges = malloc(2000 * sizeof(int*));
    int edge_count;
    
    colored_edges_correct(genome, size, edges, &edge_count);
    
    // Print results
    printf("(");
    for (int i = 0; i < edge_count; i++) {
        printf("(%d,%d)", edges[i][0], edges[i][1]);
        if (i < edge_count - 1) printf(", ");
    }
    printf(")\n");
    
    // Free memory
    for (int i = 0; i < edge_count; i++) {
        free(edges[i]);
    }
    free(edges);
    free(genome);
}

// Alternative simpler approach for the specific case
void simple_colored_edges(char* input) {
    int size;
    int* genome = parse_genome(input, &size);
    
    printf("(");
    
    // For each element in cycle
    for (int i = 0; i < size; i++) {
        if (genome[i] > 0) {
            printf("(%d,%d)", 2 * genome[i] - 1, 2 * genome[i]);
        } else {
            printf("(%d,%d)", 2 * (-genome[i]), 2 * (-genome[i]) - 1);
        }
        
        if (i < size - 1) printf(", ");
    }
    
    printf(")\n");
    
    free(genome);
}

int main() {
    // Example input: "(+1 -3 -6)(-2 +4 +5)"
    char input[1000] = "(+1 -3 -6)(-2 +4 +5)";
    
    // Simple version for demonstration
    simple_colored_edges(input);
    
    return 0;
}
```

## Explanation

The problem asks us to compute colored edges from a genome representation. In the context of genome rearrangements:

1. **Colored Edges**: These represent the connections between genes in a genome
2. **Signed Permutations**: Genes are represented with signs indicating orientation
3. **Edge Representation**: Each gene is split into two nodes (left and right)

## Key Concepts

- For a positive element `k`, we create edges `(2k-1, 2k)` 
- For a negative element `-k`, we create edges `(2k, 2k-1)`
- The edges are connected in cycles to form the adjacency structure

## Time and Space Complexity
- **Time Complexity**: O(n) where n is the number of elements in the genome
- **Space Complexity**: O(n) for storing the edges

The solution handles both positive and negative integers representing genes with their orientations, converting them into the proper colored edge representation.