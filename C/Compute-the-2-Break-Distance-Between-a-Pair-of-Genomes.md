# Rosalind Problem: Compute the 2-Break Distance Between a Pair of Genomes

## Problem Understanding

The 2-break distance between two genomes is the minimum number of 2-break operations needed to transform one genome into another. A 2-break operation cuts two edges and rejoins them in a different way, effectively rearranging genomic segments.

## Solution Approach

To compute the 2-break distance:
1. Convert genomes to adjacency lists
2. Find cycles in the breakpoint graph
3. Distance = (number of blocks - number of cycles)

## C Implementation

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_GENOME_SIZE 10000

// Structure to represent a genome
typedef struct {
    int *genes;
    int size;
} Genome;

// Function to parse genome from string
Genome parse_genome(char *str) {
    Genome genome;
    genome.size = 0;
    genome.genes = (int*)malloc(MAX_GENOME_SIZE * sizeof(int));
    
    char *token = strtok(str, " ");
    while (token != NULL) {
        genome.genes[genome.size++] = atoi(token);
        token = strtok(NULL, " ");
    }
    return genome;
}

// Function to compute 2-break distance
int compute_2break_distance(Genome genome1, Genome genome2) {
    // Number of blocks in the genomes
    int n_blocks = genome1.size;
    
    // Create adjacency list for the breakpoint graph
    // We need to handle circular chromosomes properly
    int *adjacency = (int*)calloc(2 * n_blocks + 2, sizeof(int));
    int *visited = (int*)calloc(2 * n_blocks + 2, sizeof(int));
    
    // Build adjacency list from genome1
    for (int i = 0; i < n_blocks; i++) {
        int gene = genome1.genes[i];
        int pos = (gene > 0) ? 2 * gene - 1 : -2 * gene;
        
        if (i == n_blocks - 1) {
            // Last element connects back to first for circular
            adjacency[pos] = (genome1.genes[0] > 0) ? 2 * genome1.genes[0] - 1 : -2 * genome1.genes[0];
        } else {
            int next_gene = genome1.genes[i + 1];
            adjacency[pos] = (next_gene > 0) ? 2 * next_gene - 1 : -2 * next_gene;
        }
    }
    
    // Count cycles in the breakpoint graph
    int cycles = 0;
    for (int i = 1; i <= 2 * n_blocks; i++) {
        if (!visited[i]) {
            int current = i;
            while (!visited[current]) {
                visited[current] = 1;
                current = adjacency[current];
            }
            cycles++;
        }
    }
    
    // Distance = blocks - cycles
    return n_blocks - cycles;
}

int main() {
    // Example input
    char genome1_str[] = "1 2 3 4 5 6";
    char genome2_str[] = "1 2 3 4 5 6";
    
    Genome genome1 = parse_genome(genome1_str);
    Genome genome2 = parse_genome(genome2_str);
    
    int distance = compute_2break_distance(genome1, genome2);
    printf("2-break distance: %d\n", distance);
    
    // Free memory
    free(genome1.genes);
    free(genome2.genes);
    
    return 0;
}
```

## Alternative Implementation for Better Clarity

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_GENOME_SIZE 1000

// Function to compute 2-break distance between two genomes
int compute_2break_distance(int *genome1, int *genome2, int size) {
    // For a circular genome with n genes, we have 2n breakpoints
    // The 2-break distance is: n - c where c is number of cycles
    
    // Create adjacency list for the breakpoint graph
    int *adjacency = (int*)calloc(2 * size + 1, sizeof(int));
    
    // Build adjacency from genome1 (circular)
    for (int i = 0; i < size; i++) {
        int gene1 = genome1[i];
        int gene2 = (i == size - 1) ? genome1[0] : genome1[i + 1];
        
        int pos1 = (gene1 > 0) ? 2 * gene1 - 1 : -2 * gene1;
        int pos2 = (gene2 > 0) ? 2 * gene2 - 1 : -2 * gene2;
        
        adjacency[pos1] = pos2;
    }
    
    // Count cycles using DFS
    int *visited = (int*)calloc(2 * size + 1, sizeof(int));
    int cycles = 0;
    
    for (int i = 1; i <= 2 * size; i++) {
        if (!visited[i]) {
            int current = i;
            while (!visited[current]) {
                visited[current] = 1;
                current = adjacency[current];
            }
            cycles++;
        }
    }
    
    free(adjacency);
    free(visited);
    
    return size - cycles;
}

int main() {
    // Example input
    int genome1[] = {1, 2, 3, 4, 5, 6};
    int genome2[] = {1, 2, 3, 4, 5, 6};
    int size = 6;
    
    int distance = compute_2break_distance(genome1, genome2, size);
    printf("2-break distance: %d\n", distance);
    
    return 0;
}
```

## Key Points

1. **Breakpoint Graph**: The 2-break distance is computed using the breakpoint graph where vertices represent gene ends and edges represent adjacencies.

2. **Cycle Counting**: We count cycles in the breakpoint graph to determine how many rearrangements are needed.

3. **Formula**: Distance = n - c, where n is the number of blocks and c is the number of cycles.

4. **Circular Chromosomes**: For circular genomes, we connect the last gene back to the first.

The time complexity is O(n) where n is the number of genes, and space complexity is O(n) for storing adjacency information and visited arrays.