```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_NODES 1000
#define MAX_EDGES 10000

typedef struct {
    int from;
    int to;
} Edge;

typedef struct {
    int *path;
    int length;
} Path;

// Global variables
Edge edges[MAX_EDGES];
int edge_count = 0;
int in_degree[MAX_NODES];
int out_degree[MAX_NODES];
int visited[MAX_EDGES];
int node_count = 0;

// Function to add an edge
void add_edge(int from, int to) {
    edges[edge_count].from = from;
    edges[edge_count].to = to;
    edge_count++;
    
    if (from > node_count) node_count = from;
    if (to > node_count) node_count = to;
}

// Function to find all maximal non-branching paths
void find_maximal_non_branching_paths() {
    // Initialize degrees
    memset(in_degree, 0, sizeof(in_degree));
    memset(out_degree, 0, sizeof(out_degree));
    
    for (int i = 0; i < edge_count; i++) {
        in_degree[edges[i].to]++;
        out_degree[edges[i].from]++;
    }
    
    // Find all nodes that are not 1-in-1-out
    int *non_branching_nodes = (int*)malloc((node_count + 1) * sizeof(int));
    int non_branching_count = 0;
    
    for (int i = 1; i <= node_count; i++) {
        if (in_degree[i] != 1 || out_degree[i] != 1) {
            non_branching_nodes[non_branching_count++] = i;
        }
    }
    
    // Process each non-branching node
    for (int i = 0; i < non_branching_count; i++) {
        int start_node = non_branching_nodes[i];
        
        // If out_degree is 0, skip
        if (out_degree[start_node] == 0) continue;
        
        // Start a new path from this node
        printf("%d", start_node);
        
        int current = start_node;
        int found_cycle = 0;
        
        while (1) {
            // Find the next node
            int next = -1;
            for (int j = 0; j < edge_count; j++) {
                if (edges[j].from == current && !visited[j]) {
                    next = edges[j].to;
                    visited[j] = 1;
                    break;
                }
            }
            
            // If no next node, end the path
            if (next == -1) break;
            
            // Check if we're back to start (cycle)
            if (next == start_node) {
                found_cycle = 1;
                printf("->%d", next);
                break;
            }
            
            printf("->%d", next);
            current = next;
            
            // If we reach a node with in_degree != 1 or out_degree != 1, stop
            if (in_degree[current] != 1 || out_degree[current] != 1) {
                break;
            }
        }
        
        printf("\n");
    }
    
    free(non_branching_nodes);
}

// Main function
int main() {
    // Read input from stdin
    int from, to;
    char line[100];
    
    while (fgets(line, sizeof(line), stdin)) {
        if (line[0] == '\n' || line[0] == '\0') break;
        
        // Parse the edge
        sscanf(line, "%d -> %d", &from, &to);
        add_edge(from, to);
    }
    
    find_maximal_non_branching_paths();
    
    return 0;
}
```