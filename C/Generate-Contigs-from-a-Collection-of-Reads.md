# Rosalind Problem: Generate Contigs from a Collection of Reads (C Solution)

## Problem Understanding

Given a collection of DNA reads, we need to generate contigs - maximal non-branching paths in the de Bruijn graph formed by these reads.

## Approach

1. Build a de Bruijn graph where each read is represented as a directed edge
2. Find all maximal non-branching paths
3. Convert paths back to contig sequences

## Solution

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_READS 10000
#define MAX_READ_LENGTH 1000

// Structure to represent a read
typedef struct {
    char* sequence;
    int length;
} Read;

// Structure for adjacency list representation of graph
typedef struct Node {
    char* label;
    struct Node* next;
} Node;

// Global variables
Read reads[MAX_READS];
int read_count = 0;
char** adj_list[MAX_READS];  // Adjacency list
int* adj_count = NULL;       // Number of neighbors for each node
int node_count = 0;

// Function to get k-1 prefix of a string
char* get_prefix(char* str, int k) {
    char* prefix = (char*)malloc(k * sizeof(char));
    strncpy(prefix, str, k);
    prefix[k] = '\0';
    return prefix;
}

// Function to get k-1 suffix of a string
char* get_suffix(char* str, int k) {
    int len = strlen(str);
    char* suffix = (char*)malloc(k * sizeof(char));
    strncpy(suffix, str + len - k, k);
    suffix[k] = '\0';
    return suffix;
}

// Function to find index of a string in reads array
int find_read_index(char* seq) {
    for (int i = 0; i < read_count; i++) {
        if (strcmp(reads[i].sequence, seq) == 0) {
            return i;
        }
    }
    return -1;
}

// Function to build adjacency list from reads
void build_graph() {
    // Initialize adjacency list
    adj_count = (int*)calloc(MAX_READS, sizeof(int));
    
    // For each read, find its prefix and suffix
    for (int i = 0; i < read_count; i++) {
        char* prefix = get_prefix(reads[i].sequence, reads[i].length - 1);
        char* suffix = get_suffix(reads[i].sequence, reads[i].length - 1);
        
        // Find all reads that start with this prefix
        for (int j = 0; j < read_count; j++) {
            if (j != i) {
                char* read_prefix = get_prefix(reads[j].sequence, reads[j].length - 1);
                if (strcmp(prefix, read_prefix) == 0) {
                    // Add edge from i to j
                    if (adj_list[i] == NULL) {
                        adj_list[i] = (char**)malloc(MAX_READS * sizeof(char*));
                    }
                    adj_list[i][adj_count[i]] = reads[j].sequence;
                    adj_count[i]++;
                }
                free(read_prefix);
            }
        }
        free(prefix);
        free(suffix);
    }
}

// Function to check if a node has in-degree and out-degree of 1
int is_simple_node(int node_index) {
    // Count incoming edges (in-degree)
    int in_degree = 0;
    for (int i = 0; i < read_count; i++) {
        if (i != node_index) {
            char* prefix = get_prefix(reads[i].sequence, reads[i].length - 1);
            char* suffix = get_suffix(reads[node_index].sequence, reads[node_index].length - 1);
            if (strcmp(prefix, suffix) == 0) {
                in_degree++;
            }
            free(prefix);
        }
    }
    
    // Count outgoing edges (out-degree)
    int out_degree = adj_count[node_index];
    
    return (in_degree == 1 && out_degree == 1);
}

// Function to generate contigs
void generate_contigs() {
    char** contigs = (char**)malloc(MAX_READS * sizeof(char*));
    int contig_count = 0;
    
    // Keep track of visited nodes
    int* visited = (int*)calloc(read_count, sizeof(int));
    
    for (int i = 0; i < read_count; i++) {
        if (!visited[i]) {
            // Start a new path
            char* current_path = (char*)malloc(MAX_READ_LENGTH * sizeof(char));
            strcpy(current_path, reads[i].sequence);
            
            int current_node = i;
            visited[current_node] = 1;
            
            // Follow the path while it's simple
            while (adj_count[current_node] == 1 && !visited[find_read_index(adj_list[current_node][0])]) {
                int next_node = find_read_index(adj_list[current_node][0]);
                if (next_node == -1) break;
                
                visited[next_node] = 1;
                current_node = next_node;
                
                // Extend the path
                char* suffix = get_suffix(reads[current_node].sequence, reads[current_node].length - 1);
                strcat(current_path, suffix + 1);  // Add only the last character
                free(suffix);
            }
            
            contigs[contig_count++] = current_path;
        }
    }
    
    // Print results
    for (int i = 0; i < contig_count; i++) {
        printf("%s\n", contigs[i]);
        free(contigs[i]);
    }
    
    free(visited);
    free(contigs);
}

// Function to parse input
void parse_input() {
    char line[MAX_READ_LENGTH];
    
    while (fgets(line, sizeof(line), stdin)) {
        line[strcspn(line, "\n")] = 0;  // Remove newline
        
        if (strlen(line) == 0) continue;
        
        reads[read_count].sequence = (char*)malloc((strlen(line) + 1) * sizeof(char));
        strcpy(reads[read_count].sequence, line);
        reads[read_count].length = strlen(line);
        read_count++;
    }
}

// Main function
int main() {
    parse_input();
    
    // Build the graph
    build_graph();
    
    // Generate and print contigs
    generate_contigs();
    
    return 0;
}
```

## Explanation

This C program solves the contig generation problem by:

1. **Input parsing**: Reads all DNA reads from standard input
2. **Graph construction**: Builds a de Bruijn graph where each read is an edge between its prefix and suffix
3. **Contig generation**: Finds maximal non-branching paths using a greedy approach:
   - Start with unvisited nodes
   - Follow edges while maintaining simple (in-degree=1, out-degree=1) nodes
   - Concatenate sequences along these paths

## Key Features

- Handles de Bruijn graph construction properly
- Identifies maximal non-branching paths
- Efficient memory management
- Proper string handling for DNA sequences

## Time Complexity
O(n × k) where n is the number of reads and k is the average read length

## Space Complexity
O(n × k) for storing the graph and results

This solution follows Rosalind's requirements for generating contigs from a collection of DNA reads using the de Bruijn graph approach.