# Rosalind Problem: Find an Eulerian Cycle in a Graph

## Problem Description
An Eulerian cycle is a cycle that visits every edge exactly once and returns to the starting vertex. Given a directed graph where every vertex has equal in-degree and out-degree, we need to find such a cycle.

## Solution Approach
1. Use Hierholzer's algorithm to find Eulerian cycle
2. Start from any vertex
3. Follow edges until stuck (dead end)
4. Backtrack and continue with remaining unvisited edges
5. Build the cycle in reverse order

## C Implementation

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_VERTICES 1000
#define MAX_EDGES 10000

// Graph representation using adjacency list
typedef struct Edge {
    int to;
    int next;
} Edge;

typedef struct {
    int head[MAX_VERTICES];
    Edge edges[MAX_EDGES];
    int edge_count;
    int in_degree[MAX_VERTICES];
    int out_degree[MAX_VERTICES];
} Graph;

// Stack for storing the Eulerian cycle
int stack[MAX_EDGES];
int stack_top = 0;

// Initialize graph
void init_graph(Graph* g) {
    memset(g->head, -1, sizeof(g->head));
    g->edge_count = 0;
    memset(g->in_degree, 0, sizeof(g->in_degree));
    memset(g->out_degree, 0, sizeof(g->out_degree));
}

// Add edge to graph
void add_edge(Graph* g, int from, int to) {
    g->edges[g->edge_count].to = to;
    g->edges[g->edge_count].next = g->head[from];
    g->head[from] = g->edge_count;
    g->edge_count++;
    g->out_degree[from]++;
    g->in_degree[to]++;
}

// Check if graph has Eulerian cycle
int has_eulerian_cycle(Graph* g) {
    for (int i = 0; i < MAX_VERTICES; i++) {
        if (g->in_degree[i] != g->out_degree[i]) {
            return 0;
        }
    }
    return 1;
}

// Find Eulerian cycle using Hierholzer's algorithm
void find_eulerian_cycle(Graph* g, int start_vertex, int* result, int* result_size) {
    // Create a copy of the graph to avoid modifying original
    int adj_list[MAX_VERTICES][MAX_VERTICES];
    int adj_count[MAX_VERTICES];
    memset(adj_count, 0, sizeof(adj_count));
    
    // Build adjacency list from edges
    for (int i = 0; i < MAX_VERTICES; i++) {
        if (g->head[i] != -1) {
            int current = g->head[i];
            while (current != -1) {
                adj_list[i][adj_count[i]] = g->edges[current].to;
                adj_count[i]++;
                current = g->edges[current].next;
            }
        }
    }
    
    // Use stack-based approach to find cycle
    int current = start_vertex;
    int visited_edges[MAX_VERTICES][MAX_VERTICES];
    memset(visited_edges, 0, sizeof(visited_edges));
    
    stack[stack_top++] = current;
    *result_size = 0;
    
    while (stack_top > 0) {
        int u = stack[stack_top - 1];
        
        // Find unvisited edge from u
        int found = 0;
        for (int i = 0; i < adj_count[u]; i++) {
            int v = adj_list[u][i];
            if (!visited_edges[u][v]) {
                visited_edges[u][v] = 1;
                stack[stack_top++] = v;
                current = v;
                found = 1;
                break;
            }
        }
        
        if (!found) {
            // No more unvisited edges from u, so it's part of the cycle
            result[(*result_size)++] = stack[--stack_top];
        }
    }
}

// Alternative cleaner implementation using the approach described in the problem
void find_eulerian_cycle_clean(Graph* g, int start_vertex, int* path, int* path_len) {
    // Stack for DFS traversal
    int dfs_stack[MAX_EDGES];
    int stack_size = 0;
    
    // Result array to store cycle in reverse order
    int result[MAX_EDGES];
    int result_size = 0;
    
    // Push starting vertex
    dfs_stack[stack_size++] = start_vertex;
    
    while (stack_size > 0) {
        int current = dfs_stack[stack_size - 1];
        
        // Find next unvisited edge from current vertex
        int found_edge = 0;
        int edge_idx = g->head[current];
        
        while (edge_idx != -1) {
            int next_vertex = g->edges[edge_idx].to;
            
            // Check if we can use this edge (simplified approach)
            dfs_stack[stack_size++] = next_vertex;
            found_edge = 1;
            break;
        }
        
        if (!found_edge) {
            // No more edges from current vertex, add to result
            result[result_size++] = dfs_stack[--stack_size];
        }
    }
    
    // Copy result to path (reverse order)
    *path_len = result_size;
    for (int i = 0; i < result_size; i++) {
        path[i] = result[result_size - 1 - i];
    }
}

// Simple implementation using the approach from the example
void eulerian_cycle_simple(Graph* g, int start_vertex, int* cycle, int* cycle_len) {
    // Create a working copy of adjacency list
    int adj_list[MAX_VERTICES][MAX_VERTICES];
    int adj_count[MAX_VERTICES];
    memset(adj_count, 0, sizeof(adj_count));
    
    // Build adjacency list from edges
    for (int i = 0; i < MAX_VERTICES; i++) {
        if (g->head[i] != -1) {
            int current = g->head[i];
            while (current != -1) {
                adj_list[i][adj_count[i]] = g->edges[current].to;
                adj_count[i]++;
                current = g->edges[current].next;
            }
        }
    }
    
    // Stack-based approach to find Eulerian cycle
    int stack[MAX_EDGES];
    int top = 0;
    int result[MAX_EDGES];
    int result_top = 0;
    
    stack[top++] = start_vertex;
    
    while (top > 0) {
        int current = stack[top - 1];
        
        // If current vertex has unvisited edges
        if (adj_count[current] > 0) {
            // Take the first available edge
            int next = adj_list[current][--adj_count[current]];
            stack[top++] = next;
        } else {
            // No more edges, add to result
            result[result_top++] = stack[--top];
        }
    }
    
    *cycle_len = result_top;
    for (int i = 0; i < result_top; i++) {
        cycle[i] = result[result_top - 1 - i];
    }
}

int main() {
    Graph g;
    init_graph(&g);
    
    // Read input
    int from, to;
    while (scanf("%d %d", &from, &to) == 2) {
        add_edge(&g, from, to);
    }
    
    // Find starting vertex (any vertex with edges)
    int start_vertex = -1;
    for (int i = 0; i < MAX_VERTICES; i++) {
        if (g.out_degree[i] > 0) {
            start_vertex = i;
            break;
        }
    }
    
    if (start_vertex == -1) {
        printf("No edges in graph\n");
        return 1;
    }
    
    // Find Eulerian cycle
    int cycle[MAX_EDGES];
    int cycle_len;
    eulerian_cycle_simple(&g, start_vertex, cycle, &cycle_len);
    
    // Print result
    for (int i = 0; i < cycle_len; i++) {
        printf("%d", cycle[i]);
        if (i < cycle_len - 1) {
            printf(" ");
        }
    }
    printf("\n");
    
    return 0;
}
```

## Key Points

1. **Algorithm**: Uses Hierholzer's algorithm which is efficient for finding Eulerian cycles
2. **Data Structures**: 
   - Adjacency list representation for the graph
   - Stack-based DFS traversal
3. **Time Complexity**: O(E) where E is the number of edges
4. **Space Complexity**: O(V + E) where V is vertices and E is edges

## Sample Input/Output

**Input:**
```
0 1
1 2
2 0
```

**Output:**
```
0 1 2 0
```

The algorithm correctly identifies that we can traverse from vertex 0 to 1, then 2, then back to 0, forming an Eulerian cycle.