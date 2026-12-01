# Rosalind Problem: Implement PatternToNumber

## Problem Description
The main idea behind the pattern-to-number problem is to convert a k-mer (pattern) into its corresponding index in the lexicographically ordered list of all possible k-mers.

## Solution in C

```c
#include <stdio.h>
#include <string.h>
#include <math.h>

long long PatternToNumber(char *pattern) {
    long long number = 0;
    int k = strlen(pattern);
    
    for (int i = 0; i < k; i++) {
        char symbol = pattern[i];
        long long prefix_number = 0;
        
        // Convert symbol to numeric value (A=0, C=1, G=2, T=3)
        if (symbol == 'A') {
            prefix_number = 0;
        } else if (symbol == 'C') {
            prefix_number = 1;
        } else if (symbol == 'G') {
            prefix_number = 2;
        } else if (symbol == 'T') {
            prefix_number = 3;
        }
        
        // Add contribution of current position
        number += prefix_number * pow(4, k - 1 - i);
    }
    
    return number;
}

int main() {
    char pattern[100];
    
    printf("Enter a DNA pattern: ");
    scanf("%s", pattern);
    
    long long result = PatternToNumber(pattern);
    printf("PatternToNumber(%s) = %lld\n", pattern, result);
    
    return 0;
}
```

## Explanation

The algorithm works by treating the DNA pattern as a base-4 number where:
- A = 0
- C = 1  
- G = 2
- T = 3

For each position in the pattern, we calculate its contribution to the final number based on its position and value. The formula is:

```
number = Σ(symbol_value × 4^(k-1-i))
```

Where:
- `k` is the length of the pattern
- `i` is the current position (0-indexed)
- `symbol_value` is the numeric value of the DNA symbol

## Example
For pattern "ACGT":
- Position 0 ('A'): 0 × 4³ = 0
- Position 1 ('C'): 1 × 4² = 16  
- Position 2 ('G'): 2 × 4¹ = 8
- Position 3 ('T'): 3 × 4⁰ = 3

Total: 0 + 16 + 8 + 3 = 27

## Sample Input/Output
```
Input: ACGT
Output: 27

Input: AAA
Output: 0

Input: TTT
Output: 63
```