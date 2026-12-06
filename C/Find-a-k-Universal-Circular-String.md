# Rosalind Problem: Find a k-Universal Circular String

## Problem Understanding

A k-universal circular string is a circular string that contains every possible binary string of length k as a substring. For example, for k=2, we want a circular string that contains "00", "01", "10", and "11" as substrings.

## Approach

The solution involves:
1. Generate all possible binary strings of length k
2. Create a de Bruijn graph where each node is a (k-1)-length binary string
3. Find an Eulerian cycle in this graph
4. Convert the Eulerian cycle back to a circular string

## Solution

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_N 20

// Global variables for adjacency list representation
int adj_list[MAX_N][MAX_N];
int degree[MAX_N];
int visited[MAX_N][MAX_N];
int path[MAX_N * MAX_N];
int path_len;

// Function to convert binary string to integer
int bin_to_int(char* s, int len) {
    int result = 0;
    for (int i = 0; i < len; i++) {
        result = result * 2 + (s[i] - '0');
    }
    return result;
}

// Function to convert integer to binary string
void int_to_bin(int num, char* s, int len) {
    for (int i = len - 1; i >= 0; i--) {
        s[i] = (num & 1) ? '1' : '0';
        num >>= 1;
    }
    s[len] = '\0';
}

// Function to find Eulerian cycle using Hierholzer's algorithm
void dfs(int node, int* path, int* path_len) {
    for (int i = 0; i < (1 << (MAX_N - 1)); i++) {
        if (!visited[node][i] && adj_list[node][i] > 0) {
            visited[node][i] = 1;
            dfs(i, path, path_len);
        }
    }
    path[(*path_len)++] = node;
}

// Main function to solve k-universal circular string problem
char* find_k_universal_string(int k) {
    if (k == 1) {
        char* result = malloc(3);
        strcpy(result, "01");
        return result;
    }
    
    int n = 1 << (k - 1); // Number of nodes in de Bruijn graph
    int total_edges = n * 2; // Each node has in-degree and out-degree of 2
    
    // Initialize adjacency list and degrees
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            adj_list[i][j] = 0;
            visited[i][j] = 0;
        }
        degree[i] = 0;
    }
    
    // Build de Bruijn graph
    for (int i = 0; i < n; i++) {
        char s1[k], s2[k];
        int_to_bin(i, s1, k - 1);
        
        // Create two edges: i -> (i << 1) & (n - 1) and i -> ((i << 1) | 1) & (n - 1)
        int next0 = (i << 1) & (n - 1);
        int next1 = ((i << 1) | 1) & (n - 1);
        
        adj_list[i][next0] = 1;
        adj_list[i][next1] = 1;
        degree[i] += 2;
    }
    
    // Find Eulerian cycle
    path_len = 0;
    dfs(0, path, &path_len);
    
    // Construct the result string
    char* result = malloc(n * k + 1);
    int idx = 0;
    
    // First (k-1) bits are from the starting node (0)
    for (int i = 0; i < k - 1; i++) {
        result[idx++] = '0';
    }
    
    // Add the rest of the path
    for (int i = path_len - 2; i >= 0; i--) {
        int node = path[i];
        char s[k];
        int_to_bin(node, s, k - 1);
        result[idx++] = s[k - 2]; // Add the last bit of the node
    }
    
    result[idx] = '\0';
    return result;
}

int main() {
    int k;
    printf("Enter k: ");
    scanf("%d", &k);
    
    char* result = find_k_universal_string(k);
    printf("k-universal circular string for k=%d:\n", k);
    printf("%s\n", result);
    
    free(result);
    return 0;
}
```

## Explanation

1. **Graph Construction**: We build a de Bruijn graph where each node represents a (k-1)-length binary string, and edges represent transitions between these strings.

2. **Eulerian Cycle**: We use Hierholzer's algorithm to find an Eulerian cycle in the de Bruijn graph, which corresponds to a k-universal circular string.

3. **String Construction**: The cycle is converted back into a binary string by traversing through the nodes and concatenating appropriate bits.

## Time Complexity
- O(2^k) for building the graph
- O(2^k) for finding the Eulerian cycle
- Overall: O(2^k)

## Space Complexity
- O(2^k) for storing the adjacency list and other data structures

This solution efficiently finds a k-universal circular string by leveraging the properties of de Bruijn graphs and Eulerian cycles.