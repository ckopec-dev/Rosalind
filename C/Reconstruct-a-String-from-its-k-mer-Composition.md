# Rosalind Problem: Reconstruct a String from its k-mer Composition (C Solution)

## Problem Understanding

Given a collection of k-mers, we need to reconstruct the original DNA string by finding an Eulerian path in the de Bruijn graph formed by these k-mers.

## Approach

1. Build a de Bruijn graph from k-mers
2. Find an Eulerian path through the graph
3. Reconstruct the string from the path

## C Implementation

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_KMER_LEN 1000
#define MAX_NODES 10000
#define MAX_EDGES 20000

// Structure to represent a node in the graph
typedef struct Node {
    char label[MAX_KMER_LEN];
    int in_degree;
    int out_degree;
    int visited_edges;
} Node;

// Structure to represent an edge
typedef struct Edge {
    int from_node;
    int to_node;
    int used;
} Edge;

// Global variables
Node nodes[MAX_NODES];
Edge edges[MAX_EDGES];
int node_count = 0;
int edge_count = 0;
int adjacency_list[MAX_NODES][MAX_NODES];
int adj_count[MAX_NODES] = {0};

// Function to find node index by label
int find_node_index(const char* label) {
    for (int i = 0; i < node_count; i++) {
        if (strcmp(nodes[i].label, label) == 0) {
            return i;
        }
    }
    return -1;
}

// Function to add a node
int add_node(const char* label) {
    int index = find_node_index(label);
    if (index != -1) {
        return index;
    }
    
    strcpy(nodes[node_count].label, label);
    nodes[node_count].in_degree = 0;
    nodes[node_count].out_degree = 0;
    nodes[node_count].visited_edges = 0;
    return node_count++;
}

// Function to add an edge
void add_edge(int from, int to) {
    edges[edge_count].from_node = from;
    edges[edge_count].to_node = to;
    edges[edge_count].used = 0;
    edge_count++;
    
    // Update degrees
    nodes[from].out_degree++;
    nodes[to].in_degree++;
    
    // Add to adjacency list
    adjacency_list[from][adj_count[from]++] = to;
}

// Function to build the de Bruijn graph
void build_graph(char** kmers, int kmer_count, int k) {
    for (int i = 0; i < kmer_count; i++) {
        // Extract prefix and suffix
        char prefix[MAX_KMER_LEN];
        char suffix[MAX_KMER_LEN];
        
        strncpy(prefix, kmers[i], k - 1);
        prefix[k - 1] = '\0';
        
        strncpy(suffix, kmers[i] + 1, k - 1);
        suffix[k - 1] = '\0';
        
        // Add nodes if they don't exist
        int prefix_idx = add_node(prefix);
        int suffix_idx = add_node(suffix);
        
        // Add edge from prefix to suffix
        add_edge(prefix_idx, suffix_idx);
    }
}

// Function to find Eulerian path using Hierholzer's algorithm
void eulerian_path(int start_node, char* result, int* result_len) {
    int stack[MAX_NODES];
    int stack_top = 0;
    int current = start_node;
    
    // Build the path in reverse order
    char path[MAX_NODES][MAX_KMER_LEN];
    int path_len = 0;
    
    stack[stack_top++] = current;
    
    while (stack_top > 0) {
        int node = stack[stack_top - 1];
        
        // Find unvisited edge
        int found_edge = 0;
        for (int i = 0; i < adj_count[node]; i++) {
            int neighbor = adjacency_list[node][i];
            if (!edges[edge_count - adj_count[node] + i].used) {
                edges[edge_count - adj_count[node] + i].used = 1;
                stack[stack_top++] = neighbor;
                found_edge = 1;
                break;
            }
        }
        
        if (!found_edge) {
            // Backtrack and add to path
            stack_top--;
            strcpy(path[path_len++], nodes[node].label);
        }
    }
    
    // Reverse the path to get correct order
    int len = strlen(nodes[start_node].label);
    *result_len = 0;
    
    // First k-1 characters from first node
    for (int i = 0; i < len; i++) {
        result[(*result_len)++] = nodes[start_node].label[i];
    }
    
    // Add remaining characters from subsequent nodes
    for (int i = path_len - 2; i >= 0; i--) {
        result[(*result_len)++] = nodes[path[i]].label[len - 1];
    }
}

// Function to find starting node (with out_degree > in_degree)
int find_start_node() {
    for (int i = 0; i < node_count; i++) {
        if (nodes[i].out_degree > nodes[i].in_degree) {
            return i;
        }
    }
    // If no such node, start from any node
    return 0;
}

// Main function to solve the problem
char* reconstruct_string(char** kmers, int kmer_count, int k) {
    // Build de Bruijn graph
    build_graph(kmers, kmer_count, k);
    
    // Find starting node
    int start_node = find_start_node();
    
    // Reconstruct string using Eulerian path
    char* result = (char*)malloc(MAX_KMER_LEN * sizeof(char));
    int result_len;
    
    eulerian_path(start_node, result, &result_len);
    
    return result;
}

int main() {
    // Example input
    int k = 4;
    char* kmers[] = {"CTTA", "GCCT", "AATG"};
    int kmer_count = 3;
    
    char* reconstructed = reconstruct_string(kmers, kmer_count, k);
    
    printf("Reconstructed string: %s\n", reconstructed);
    
    free(reconstructed);
    return 0;
}
```

## Key Points

1. **Graph Construction**: Build a de Bruijn graph where each k-mer becomes an edge between its prefix and suffix.

2. **Eulerian Path Finding**: Use Hierholzer's algorithm to find the Eulerian path through the graph.

3. **Reconstruction**: Follow the path to reconstruct the original string by concatenating appropriate parts of the k-mers.

4. **Memory Management**: Properly allocate and free memory for dynamic data structures.

## Time Complexity
- Building the graph: O(n × k) where n is number of k-mers
- Finding Eulerian path: O(n + m) where m is number of edges
- Overall: O(n × k)

## Space Complexity
O(n × k) for storing nodes and edges in the graph

This solution handles the core requirements of reconstructing a string from its k-mer composition as specified in the Rosalind problem.