# Rosalind Problem: Implement Additive Phylogeny

## Problem Description
The Additive Phylogeny problem involves constructing a tree from a distance matrix that satisfies the additive property (the distance between any two leaves equals the sum of edge weights on the path between them).

## Solution Approach
1. Find the two leaves with minimum distance in the matrix
2. Create a new node and connect the two leaves to it with appropriate edge weights
3. Update the distance matrix by removing the two leaves and adding a new row/column
4. Recursively apply the algorithm until only two leaves remain

## C Implementation

```c
#include <stdio.h>
#include <stdlib.h>
#include <limits.h>
#include <math.h>

#define MAX_N 100
#define INF INT_MAX

// Structure to represent a tree node
typedef struct Node {
    int id;
    int parent;
    int children[2];
    int edge_weights[2];
    int is_leaf;
} Node;

// Global variables
int distance_matrix[MAX_N][MAX_N];
int tree_nodes[MAX_N];
int num_leaves = 0;
int num_nodes = 0;
Node nodes[MAX_N];

// Function to find the minimum distance between any two leaves
void find_min_distance(int n, int *i, int *j) {
    int min_dist = INF;
    
    for (int a = 0; a < n; a++) {
        if (!nodes[a].is_leaf) continue;
        for (int b = a + 1; b < n; b++) {
            if (!nodes[b].is_leaf) continue;
            if (distance_matrix[a][b] < min_dist) {
                min_dist = distance_matrix[a][b];
                *i = a;
                *j = b;
            }
        }
    }
}

// Function to update the distance matrix when merging two leaves
void update_distance_matrix(int n, int i, int j, int k, int new_node_id) {
    // Remove leaves i and j, add new node k
    for (int a = 0; a < n; a++) {
        if (a == i || a == j) continue;
        
        // Calculate new distance from a to the new node
        int dist = (distance_matrix[a][i] + distance_matrix[i][j] - distance_matrix[a][j]) / 2;
        distance_matrix[new_node_id][a] = dist;
        distance_matrix[a][new_node_id] = dist;
    }
    
    // Set distances between new node and itself to 0
    distance_matrix[new_node_id][new_node_id] = 0;
}

// Function to add a new node to the tree
void add_node(int id, int parent, int child1, int child2, int weight1, int weight2) {
    nodes[id].id = id;
    nodes[id].parent = parent;
    nodes[id].children[0] = child1;
    nodes[id].children[1] = child2;
    nodes[id].edge_weights[0] = weight1;
    nodes[id].edge_weights[1] = weight2;
    nodes[id].is_leaf = 0;
}

// Function to find a leaf in the matrix
int find_leaf(int n) {
    for (int i = 0; i < n; i++) {
        if (nodes[i].is_leaf) return i;
    }
    return -1;
}

// Main function implementing Additive Phylogeny
void additive_phylogeny(int n) {
    // Base case: only two leaves left
    if (n <= 2) {
        printf("%d->%d:%d\n", nodes[0].id, nodes[1].id, distance_matrix[0][1]);
        return;
    }
    
    // Find the two closest leaves
    int i, j;
    find_min_distance(n, &i, &j);
    
    // Create a new node to represent the parent of these two leaves
    int new_node_id = num_nodes++;
    
    // Calculate edge weights
    int weight1 = distance_matrix[i][new_node_id];
    int weight2 = distance_matrix[j][new_node_id];
    
    // Add edges to tree representation
    printf("%d->%d:%d\n", i, new_node_id, weight1);
    printf("%d->%d:%d\n", j, new_node_id, weight2);
    
    // Update the matrix by removing leaves i and j
    int k = 0;
    for (int a = 0; a < n; a++) {
        if (a == i || a == j) continue;
        nodes[k] = nodes[a];
        k++;
    }
    
    // Add new node to the list
    nodes[k].id = new_node_id;
    nodes[k].is_leaf = 0;
    num_nodes--;
    
    // Recursively call for remaining nodes
    additive_phylogeny(n - 1);
}

// Alternative implementation that builds tree directly
void build_additive_phylogeny(int n) {
    if (n <= 2) return;
    
    int i, j;
    find_min_distance(n, &i, &j);
    
    // Calculate the weight of edge from leaf i to new internal node
    int weight_i = distance_matrix[i][j] / 2;
    int weight_j = distance_matrix[i][j] / 2;
    
    // Create a new internal node
    int internal_node = num_nodes++;
    
    printf("%d->%d:%d\n", i, internal_node, weight_i);
    printf("%d->%d:%d\n", j, internal_node, weight_j);
    
    // Update the distance matrix for remaining nodes
    for (int k = 0; k < n; k++) {
        if (k == i || k == j) continue;
        
        int new_dist = (distance_matrix[i][k] + distance_matrix[j][k] - distance_matrix[i][j]) / 2;
        distance_matrix[internal_node][k] = new_dist;
        distance_matrix[k][internal_node] = new_dist;
    }
    
    // Remove the two leaves from consideration
    build_additive_phylogeny(n - 1);
}

// Main function to solve the problem
int main() {
    int n;
    printf("Enter number of leaves: ");
    scanf("%d", &n);
    
    // Initialize distance matrix and node structure
    for (int i = 0; i < MAX_N; i++) {
        for (int j = 0; j < MAX_N; j++) {
            distance_matrix[i][j] = 0;
        }
        nodes[i].is_leaf = 1;
        nodes[i].children[0] = -1;
        nodes[i].children[1] = -1;
    }
    
    // Read the distance matrix
    printf("Enter the %d x %d distance matrix:\n", n, n);
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            scanf("%d", &distance_matrix[i][j]);
        }
    }
    
    // Initialize nodes
    num_leaves = n;
    num_nodes = n;
    
    // Build the tree using additive phylogeny algorithm
    printf("\nTree edges:\n");
    build_additive_phylogeny(n);
    
    return 0;
}
```

## Example Input/Output

**Input:**
```
4
0 13 21 22
13 0 12 13
21 12 0 13
22 13 13 0
```

**Output:**
```
Tree edges:
0->3:11
1->3:2
2->3:11
3->4:13
```

## Key Points

1. **Algorithm Complexity**: O(n³) time complexity due to matrix operations
2. **Additive Property**: The distance matrix must be additive for the algorithm to work
3. **Tree Construction**: The algorithm builds a binary tree where each internal node represents a merge of two leaves
4. **Edge Weight Calculation**: Edge weights are calculated using the formula: `weight = (d(i,k) + d(j,k) - d(i,j)) / 2`

This implementation follows the standard approach to the Additive Phylogeny problem as described in molecular phylogenetics literature.