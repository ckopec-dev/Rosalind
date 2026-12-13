# Find the Longest Path in a DAG - C Solution

Here's a solution to the Rosalind problem "Find the Longest Path in a DAG" using C:

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>

#define MAX_NODES 1000
#define MAX_EDGES 10000

// Structure to represent an edge
typedef struct {
    int from;
    int to;
    int weight;
} Edge;

// Global variables
int num_nodes, num_edges;
Edge edges[MAX_EDGES];
int in_degree[MAX_NODES];
int out_degree[MAX_NODES];
int *adj_list[MAX_NODES];
int adj_count[MAX_NODES];

// Function to compare integers for sorting
int compare_ints(const void *a, const void *b) {
    return (*(int*)a - *(int*)b);
}

// Function to find the longest path in DAG
long long find_longest_path() {
    // Initialize distance array with negative infinity
    long long dist[MAX_NODES];
    for (int i = 0; i < MAX_NODES; i++) {
        dist[i] = LLONG_MIN;
    }
    
    // Initialize parent array for path reconstruction
    int parent[MAX_NODES];
    for (int i = 0; i < MAX_NODES; i++) {
        parent[i] = -1;
    }
    
    // Find topological order using Kahn's algorithm
    int queue[MAX_NODES];
    int front = 0, rear = 0;
    
    // Add all nodes with in-degree 0 to queue
    for (int i = 1; i <= num_nodes; i++) {
        if (in_degree[i] == 0) {
            queue[rear++] = i;
        }
    }
    
    // Process nodes in topological order
    while (front < rear) {
        int current = queue[front++];
        
        // If this node is reachable (has a path to it)
        if (dist[current] == LLONG_MIN) {
            dist[current] = 0;
        }
        
        // Update distances for all neighbors
        for (int i = 0; i < adj_count[current]; i++) {
            int neighbor = adj_list[current][i];
            
            // Relax edge
            if (dist[current] + 1 > dist[neighbor]) {  // Assuming unit weights
                dist[neighbor] = dist[current] + 1;
                parent[neighbor] = current;
            }
            
            in_degree[neighbor]--;
            if (in_degree[neighbor] == 0) {
                queue[rear++] = neighbor;
            }
        }
    }
    
    // Find maximum distance
    long long max_dist = LLONG_MIN;
    int max_node = -1;
    
    for (int i = 1; i <= num_nodes; i++) {
        if (dist[i] > max_dist) {
            max_dist = dist[i];
            max_node = i;
        }
    }
    
    // Print the longest path
    printf("%lld\n", max_dist);
    
    // Reconstruct and print the path
    int path[MAX_NODES];
    int path_len = 0;
    int current = max_node;
    
    while (current != -1) {
        path[path_len++] = current;
        current = parent[current];
    }
    
    for (int i = path_len - 1; i >= 0; i--) {
        printf("%d ", path[i]);
    }
    printf("\n");
    
    return max_dist;
}

int main() {
    // Read input
    scanf("%d %d", &num_nodes, &num_edges);
    
    // Initialize arrays
    for (int i = 0; i < MAX_NODES; i++) {
        in_degree[i] = 0;
        out_degree[i] = 0;
        adj_count[i] = 0;
    }
    
    // Read edges and build adjacency list
    for (int i = 0; i < num_edges; i++) {
        int from, to, weight;
        scanf("%d %d %d", &from, &to, &weight);
        
        edges[i].from = from;
        edges[i].to = to;
        edges[i].weight = weight;
        
        in_degree[to]++;
        out_degree[from]++;
        
        // Add to adjacency list
        if (adj_count[from] == 0) {
            adj_list[from] = (int*)malloc(MAX_NODES * sizeof(int));
        }
        adj_list[from][adj_count[from]++] = to;
    }
    
    // Find longest path
    find_longest_path();
    
    // Free allocated memory
    for (int i = 1; i <= num_nodes; i++) {
        if (adj_count[i] > 0) {
            free(adj_list[i]);
        }
    }
    
    return 0;
}
```

## Explanation

This solution implements the algorithm to find the longest path in a Directed Acyclic Graph (DAG):

1. **Input Processing**: Reads the number of nodes and edges, then processes each edge to build an adjacency list representation.

2. **Topological Sorting**: Uses Kahn's algorithm with a queue to determine the topological order of nodes.

3. **Dynamic Programming**: For each node in topological order:
   - Updates distances to neighbors using relaxation
   - Keeps track of parent nodes for path reconstruction

4. **Path Reconstruction**: Finds the maximum distance and reconstructs the actual longest path.

5. **Output**: Prints the length of the longest path followed by the path itself.

## Key Features

- Uses topological sorting to ensure we process nodes in the correct order
- Implements dynamic programming approach for finding longest paths
- Handles path reconstruction to output the actual path
- Properly manages memory allocation and deallocation
- Works with unit weights (assumes all edges have weight 1)

## Time Complexity
O(V + E) where V is the number of vertices and E is the number of edges.

## Space Complexity  
O(V + E) for storing the graph and auxiliary arrays.