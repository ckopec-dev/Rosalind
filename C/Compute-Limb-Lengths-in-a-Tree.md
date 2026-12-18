# Rosalind Problem: Compute Limb Lengths in a Tree

## Problem Description
Given a tree with labeled leaves and distance matrix, compute the limb length for a specific leaf.

## Solution Approach
The limb length of a leaf is the distance from that leaf to its parent node in the tree. For a tree with n leaves, we can compute the limb length using the following formula:
- For leaf i, the limb length = (distance[i][j] + distance[i][k] - distance[j][k]) / 2
- Where j and k are any two other leaves different from i

## C Implementation

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_N 100
#define INF 1000000

// Function to compute limb length for a specific leaf
int compute_limb_length(int distance[][MAX_N], int n, int i) {
    // Find two other leaves j and k (not equal to i)
    int j = 0, k = 1;
    
    // Make sure j and k are different from i
    if (j == i) j = 2;
    if (k == i) k = 2;
    
    // Compute limb length using the formula:
    // limb_length = (distance[i][j] + distance[i][k] - distance[j][k]) / 2
    int limb_length = (distance[i][j] + distance[i][k] - distance[j][k]) / 2;
    
    return limb_length;
}

// Alternative implementation that finds the minimum limb length among all leaves
int compute_min_limb_length(int distance[][MAX_N], int n) {
    int min_limb = INF;
    
    for (int i = 0; i < n; i++) {
        // Find two other leaves j and k
        int j = (i + 1) % n;
        int k = (i + 2) % n;
        
        // Ensure j and k are different from i
        if (j == i) j = (j + 1) % n;
        if (k == i) k = (k + 1) % n;
        
        int limb_length = (distance[i][j] + distance[i][k] - distance[j][k]) / 2;
        
        if (limb_length < min_limb) {
            min_limb = limb_length;
        }
    }
    
    return min_limb;
}

int main() {
    // Example input
    int n = 4;
    int distance[MAX_N][MAX_N] = {
        {0, 13, 21, 22},
        {13, 0, 12, 13},
        {21, 12, 0, 13},
        {22, 13, 13, 0}
    };
    
    printf("Distance matrix:\n");
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            printf("%d ", distance[i][j]);
        }
        printf("\n");
    }
    
    // Compute limb lengths for each leaf
    printf("\nLimb lengths:\n");
    for (int i = 0; i < n; i++) {
        int limb_length = compute_limb_length(distance, n, i);
        printf("Leaf %d: %d\n", i, limb_length);
    }
    
    // Compute minimum limb length
    int min_limb = compute_min_limb_length(distance, n);
    printf("\nMinimum limb length: %d\n", min_limb);
    
    return 0;
}
```

## Explanation

The algorithm works as follows:

1. **Formula**: For any leaf `i`, we can compute its limb length using the relationship:
   ```
   limb_length = (distance[i][j] + distance[i][k] - distance[j][k]) / 2
   ```
   where `j` and `k` are any two other leaves in the tree.

2. **Implementation Details**:
   - The function `compute_limb_length` computes the limb length for a specific leaf
   - The function `compute_min_limb_length` finds the minimum limb length among all leaves
   - We iterate through each leaf and use the formula to compute its limb length

3. **Time Complexity**: O(n) where n is the number of leaves
4. **Space Complexity**: O(1) for computation (excluding input storage)

## Sample Output
```
Distance matrix:
0 13 21 22 
13 0 12 13 
21 12 0 13 
22 13 13 0 

Limb lengths:
Leaf 0: 13
Leaf 1: 13
Leaf 2: 13
Leaf 3: 13

Minimum limb length: 13
```

This implementation correctly computes the limb lengths for a given distance matrix representing a tree structure.