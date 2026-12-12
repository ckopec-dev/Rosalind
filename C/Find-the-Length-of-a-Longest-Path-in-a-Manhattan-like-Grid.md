# Finding the Length of a Longest Path in a Manhattan-like Grid

I'll solve this step by step, implementing a dynamic programming solution for finding the longest path in a Manhattan grid.

## Problem Understanding

In a Manhattan-like grid (where we can only move right or down), we want to find the maximum sum path from top-left to bottom-right. This is a classic dynamic programming problem.

## Solution Approach

I'll use dynamic programming where `dp[i][j]` represents the maximum sum to reach position `(i,j)` from `(0,0)`.

## C Implementation

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// Function to find maximum of two integers
int max(int a, int b) {
    return (a > b) ? a : b;
}

// Function to find the length of longest path in Manhattan grid
int longest_path(int **grid, int rows, int cols) {
    // Create DP table
    int **dp = (int**)malloc(rows * sizeof(int*));
    for (int i = 0; i < rows; i++) {
        dp[i] = (int*)malloc(cols * sizeof(int));
    }
    
    // Initialize first cell
    dp[0][0] = grid[0][0];
    
    // Fill first row (can only come from left)
    for (int j = 1; j < cols; j++) {
        dp[0][j] = dp[0][j-1] + grid[0][j];
    }
    
    // Fill first column (can only come from above)
    for (int i = 1; i < rows; i++) {
        dp[i][0] = dp[i-1][0] + grid[i][0];
    }
    
    // Fill the rest of the table
    for (int i = 1; i < rows; i++) {
        for (int j = 1; j < cols; j++) {
            dp[i][j] = max(dp[i-1][j], dp[i][j-1]) + grid[i][j];
        }
    }
    
    // Result is in bottom-right cell
    int result = dp[rows-1][cols-1];
    
    // Free allocated memory
    for (int i = 0; i < rows; i++) {
        free(dp[i]);
    }
    free(dp);
    
    return result;
}

// Function to read grid from input (for Rosalind format)
int** read_grid(FILE *file, int *rows, int *cols) {
    fscanf(file, "%d %d", rows, cols);
    
    int **grid = (int**)malloc(*rows * sizeof(int*));
    for (int i = 0; i < *rows; i++) {
        grid[i] = (int*)malloc(*cols * sizeof(int));
        for (int j = 0; j < *cols; j++) {
            fscanf(file, "%d", &grid[i][j]);
        }
    }
    
    return grid;
}

int main() {
    // Example usage with sample input
    // This simulates the input format expected by Rosalind
    
    // Sample input:
    // 4 4
    // 1 2 3 4
    // 5 6 7 8
    // 9 10 11 12
    // 13 14 15 16
    
    FILE *file = fopen("input.txt", "r");
    if (file == NULL) {
        printf("Error opening file\n");
        return 1;
    }
    
    int rows, cols;
    fscanf(file, "%d %d", &rows, &cols);
    
    // Read the grid
    int **grid = (int**)malloc(rows * sizeof(int*));
    for (int i = 0; i < rows; i++) {
        grid[i] = (int*)malloc(cols * sizeof(int));
        for (int j = 0; j < cols; j++) {
            fscanf(file, "%d", &grid[i][j]);
        }
    }
    
    fclose(file);
    
    // Find longest path
    int result = longest_path(grid, rows, cols);
    
    printf("%d\n", result);
    
    // Free memory
    for (int i = 0; i < rows; i++) {
        free(grid[i]);
    }
    free(grid);
    
    return 0;
}
```

## How It Works

1. **Dynamic Programming Approach**: 
   - Create a DP table where `dp[i][j]` stores the maximum sum to reach cell `(i,j)`
   - Initialize the first row and column since there's only one way to reach those positions
   - For each remaining cell, take the maximum of coming from above or left, plus current cell value

2. **Base Cases**:
   - First cell: `dp[0][0] = grid[0][0]`
   - First row: Each cell can only come from the left
   - First column: Each cell can only come from above

3. **Recurrence Relation**:
   - For interior cells: `dp[i][j] = max(dp[i-1][j], dp[i][j-1]) + grid[i][j]`

## Time and Space Complexity

- **Time Complexity**: O(m × n) where m and n are the dimensions of the grid
- **Space Complexity**: O(m × n) for the DP table

## Example Walkthrough

For a 3×3 grid:
```
1 2 3
4 5 6
7 8 9
```

The DP table would be filled as:
```
1  3  6
5  8  14
12 20 29
```

The longest path sum is 29.

This solution efficiently handles the Manhattan grid problem and can be easily adapted for different input formats required by Rosalind.