# Rosalind Problem: Compute the Hamming Distance Between Two Strings

## Problem Description
The Hamming distance between two strings of equal length is the number of positions at which the corresponding symbols are different. Given two strings of equal length, we need to compute their Hamming distance.

## Solution in C

```c
#include <stdio.h>
#include <string.h>

int hamming_distance(char *str1, char *str2) {
    int distance = 0;
    int length = strlen(str1);
    
    for (int i = 0; i < length; i++) {
        if (str1[i] != str2[i]) {
            distance++;
        }
    }
    
    return distance;
}

int main() {
    char str1[1000];
    char str2[1000];
    
    // Read two strings from stdin
    fgets(str1, sizeof(str1), stdin);
    fgets(str2, sizeof(str2), stdin);
    
    // Remove newline characters if present
    str1[strcspn(str1, "\n")] = '\0';
    str2[strcspn(str2, "\n")] = '\0';
    
    // Calculate and print Hamming distance
    printf("%d\n", hamming_distance(str1, str2));
    
    return 0;
}
```

## Explanation

1. **Function `hamming_distance`**: 
   - Takes two string pointers as parameters
   - Iterates through each character position
   - Compares characters at each position
   - Increments counter when characters differ
   - Returns the total count of differences

2. **Main function**:
   - Reads two strings from standard input using `fgets()`
   - Removes newline characters using `strcspn()` and null termination
   - Calls the hamming_distance function and prints the result

## Sample Input/Output

**Input:**
```
GAGCCTACTAACGGGAT
CATCGGTATCGCCCGTT
```

**Output:**
```
7
```

## Time and Space Complexity
- **Time Complexity**: O(n) where n is the length of the strings
- **Space Complexity**: O(1) excluding input storage

The solution handles strings of equal length as required by the problem and efficiently computes the Hamming distance by comparing characters position by position.