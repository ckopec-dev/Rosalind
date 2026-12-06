# Finding an Eulerian Path in a Graph - C Solution

## Problem Understanding

An Eulerian path is a path that visits every edge exactly once. For a directed graph, this means:
- All vertices have equal in-degree and out-degree (Eulerian cycle)
- Or exactly one vertex has out-degree - in-degree = 1 (start vertex)
- Or exactly one vertex has in-degree - out-degree = 1 (end vertex)
- All other vertices have equal in-degree and out-degree

## Solution Approach

1. Parse input to build adjacency list representation
2. Find the starting vertex (vertex with out-degree - in-degree = 1)
3. Use Hierholzer's algorithm to find Eulerian path
4. Output the path

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_NODES 2000
#define MAX_EDGES 5000

// Graph structure
typedef struct Edge {
    int to;
    struct Edge* next;
} Edge;

typedef struct {
    Edge* adj[MAX_NODES];
    int in_degree[MAX_NODES];
    int out_degree[MAX_NODES];
    int num_vertices;
    int num_edges;
} Graph;

// Stack for DFS traversal
int stack[MAX_EDGES];
int stack_top = 0;

// Initialize graph
Graph* create_graph() {
    Graph* g = (Graph*)malloc(sizeof(Graph));
    memset(g, 0, sizeof(Graph));
    return g;
}

// Add edge to graph
void add_edge(Graph* g, int from, int to) {
    Edge* new_edge = (Edge*)malloc(sizeof(Edge));
    new_edge->to = to;
    new_edge->next = g->adj[from];
    g->adj[from] = new_edge;
    
    g->out_degree[from]++;
    g->in_degree[to]++;
    g->num_edges++;
}

// Find starting vertex for Eulerian path
int find_start_vertex(Graph* g) {
    int start = -1;
    int end = -1;
    int unbalanced_count = 0;
    
    for (int i = 1; i <= g->num_vertices; i++) {
        int diff = g->out_degree[i] - g->in_degree[i];
        if (diff == 1) {
            start = i;
            unbalanced_count++;
        } else if (diff == -1) {
            end = i;
            unbalanced_count++;
        } else if (diff != 0) {
            unbalanced_count++;
        }
    }
    
    // If no unbalanced vertices, start from any vertex with out-degree > 0
    if (unbalanced_count == 0) {
        for (int i = 1; i <= g->num_vertices; i++) {
            if (g->out_degree[i] > 0) {
                return i;
            }
        }
    }
    
    // If exactly one unbalanced vertex with out-degree - in-degree = 1
    if (unbalanced_count == 2 && start != -1) {
        return start;
    }
    
    // Default case: start from first vertex with out-degree > 0
    for (int i = 1; i <= g->num_vertices; i++) {
        if (g->out_degree[i] > 0) {
            return i;
        }
    }
    
    return 1;
}

// DFS to find Eulerian path using Hierholzer's algorithm
void dfs(int vertex, Graph* g, int* path, int* path_index) {
    while (g->adj[vertex] != NULL) {
        Edge* edge = g->adj[vertex];
        g->adj[vertex] = edge->next;
        
        dfs(edge->to, g, path, path_index);
    }
    
    path[(*path_index)++] = vertex;
}

// Find Eulerian path
void find_eulerian_path(Graph* g, int* path) {
    int start_vertex = find_start_vertex(g);
    int path_index = 0;
    
    dfs(start_vertex, g, path, &path_index);
    
    // Reverse the path since we built it backwards
    for (int i = 0; i < path_index / 2; i++) {
        int temp = path[i];
        path[i] = path[path_index - 1 - i];
        path[path_index - 1 - i] = temp;
    }
}

// Main function to solve the problem
int main() {
    Graph* g = create_graph();
    
    // Read input
    int from, to;
    char line[100];
    
    while (fgets(line, sizeof(line), stdin)) {
        if (line[0] == '\n' || line[0] == '\r') break;
        
        // Parse the edge
        sscanf(line, "%d %d", &from, &to);
        
        // Update number of vertices
        if (from > g->num_vertices) g->num_vertices = from;
        if (to > g->num_vertices) g->num_vertices = to;
        
        add_edge(g, from, to);
    }
    
    // Find Eulerian path
    int* path = (int*)malloc((g->num_edges + 1) * sizeof(int));
    find_eulerian_path(g, path);
    
    // Print the path
    for (int i = 0; i < g->num_edges + 1; i++) {
        printf("%d", path[i]);
        if (i < g->num_edges) printf(" ");
    }
    printf("\n");
    
    // Free memory
    for (int i = 1; i <= g->num_vertices; i++) {
        Edge* current = g->adj[i];
        while (current != NULL) {
            Edge* temp = current;
            current = current->next;
            free(temp);
        }
    }
    free(g);
    free(path);
    
    return 0;
}
```

## Key Points

1. **Graph Representation**: Uses adjacency list with edge structures
2. **Degree Tracking**: Maintains in-degree and out-degree for each vertex
3. **Start Vertex Selection**: Finds the correct starting point based on degree differences
4. **Hierholzer's Algorithm**: Efficiently finds Eulerian path by traversing edges and backtracking
5. **Path Reversal**: Since we build the path backwards during DFS, we reverse it at the end

## Time Complexity
- O(E + V) where E is number of edges and V is number of vertices

## Space Complexity  
- O(E + V) for storing the graph and path

This solution handles the specific requirements of finding an Eulerian path in a directed graph as specified in the Rosalind problem.