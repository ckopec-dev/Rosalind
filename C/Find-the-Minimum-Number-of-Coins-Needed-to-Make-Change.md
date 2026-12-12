# Rosalind Problem: Find the Minimum Number of Coins Needed to Make Change

## Problem Description
Given an amount of money and a set of coin denominations, find the minimum number of coins needed to make that amount.

## Solution in C

```c
#include <stdio.h>
#include <stdlib.h>
#include <limits.h>

int minCoins(int coins[], int m, int V) {
    // dp[i] will store the minimum number of coins needed for amount i
    int *dp = (int*)malloc((V + 1) * sizeof(int));
    
    // Initialize all values as infinite
    for (int i = 0; i <= V; i++) {
        dp[i] = INT_MAX;
    }
    
    // Base case: 0 coins needed to make amount 0
    dp[0] = 0;
    
    // Fill dp[] array from bottom up
    for (int i = 1; i <= V; i++) {
        for (int j = 0; j < m; j++) {
            if (coins[j] <= i) {
                int sub_res = dp[i - coins[j]];
                if (sub_res != INT_MAX && sub_res + 1 < dp[i]) {
                    dp[i] = sub_res + 1;
                }
            }
        }
    }
    
    int result = dp[V];
    free(dp);
    
    return (result == INT_MAX) ? -1 : result;
}

int main() {
    // Read the target amount
    int V;
    printf("Enter the target amount: ");
    scanf("%d", &V);
    
    // Read number of coin denominations
    int m;
    printf("Enter number of coin denominations: ");
    scanf("%d", &m);
    
    // Read coin denominations
    int *coins = (int*)malloc(m * sizeof(int));
    printf("Enter coin denominations: ");
    for (int i = 0; i < m; i++) {
        scanf("%d", &coins[i]);
    }
    
    // Find minimum coins needed
    int result = minCoins(coins, m, V);
    
    if (result == -1) {
        printf("It's not possible to make change for the given amount.\n");
    } else {
        printf("Minimum number of coins needed: %d\n", result);
    }
    
    free(coins);
    return 0;
}
```

## Example Usage

**Input:**
```
Enter the target amount: 10
Enter number of coin denominations: 3
Enter coin denominations: 1 3 5
```

**Output:**
```
Minimum number of coins needed: 2
```

## Explanation

This solution uses dynamic programming to solve the minimum coin change problem:

1. **Initialization**: Create a DP array where `dp[i]` represents the minimum number of coins needed to make amount `i`.

2. **Base Case**: `dp[0] = 0` since zero coins are needed to make amount 0.

3. **Fill DP Array**: For each amount from 1 to V, try using each coin denomination and take the minimum.

4. **Result**: `dp[V]` contains the minimum number of coins needed for the target amount.

## Time and Space Complexity

- **Time Complexity**: O(V × m) where V is the target amount and m is the number of coin denominations
- **Space Complexity**: O(V) for the DP array

## Alternative Input Format (for Rosalind-specific input)

If you need to read from a file or handle specific input format:

```c
#include <stdio.h>
#include <stdlib.h>
#include <limits.h>

int minCoins(int coins[], int m, int V) {
    int *dp = (int*)malloc((V + 1) * sizeof(int));
    
    for (int i = 0; i <= V; i++) {
        dp[i] = INT_MAX;
    }
    
    dp[0] = 0;
    
    for (int i = 1; i <= V; i++) {
        for (int j = 0; j < m; j++) {
            if (coins[j] <= i) {
                int sub_res = dp[i - coins[j]];
                if (sub_res != INT_MAX && sub_res + 1 < dp[i]) {
                    dp[i] = sub_res + 1;
                }
            }
        }
    }
    
    int result = dp[V];
    free(dp);
    
    return (result == INT_MAX) ? -1 : result;
}

int main() {
    // For Rosalind input format
    int V, m;
    
    // Read target amount and number of coins
    scanf("%d", &V);
    scanf("%d", &m);
    
    // Read coin denominations
    int *coins = (int*)malloc(m * sizeof(int));
    for (int i = 0; i < m; i++) {
        scanf("%d", &coins[i]);
    }
    
    // Get result
    int result = minCoins(coins, m, V);
    printf("%d\n", result);
    
    free(coins);
    return 0;
}
```