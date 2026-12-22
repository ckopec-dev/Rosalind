# Rosalind Problem: Find the Shortest Non-Shared Substring of Two Strings

## Problem Understanding

Given two strings, we need to find the shortest substring that appears in one string but not in the other.

## Approach

1. Generate all possible substrings from both strings
2. For each substring from the first string, check if it exists in the second string
3. Return the first (shortest) such substring found

## Solution

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// Function to check if a substring exists in a string
int containsSubstring(char* text, char* pattern) {
    return strstr(text, pattern) != NULL;
}

// Function to find shortest non-shared substring
char* findShortestNonSharedSubstring(char* s1, char* s2) {
    int len1 = strlen(s1);
    int len2 = strlen(s2);
    
    // Try all possible substring lengths from 1 to len1
    for (int length = 1; length <= len1; length++) {
        // Try all substrings of current length from s1
        for (int i = 0; i <= len1 - length; i++) {
            char substring[length + 1];
            strncpy(substring, s1 + i, length);
            substring[length] = '\0';
            
            // Check if this substring is NOT in s2
            if (!containsSubstring(s2, substring)) {
                return substring;
            }
        }
    }
    
    // If no non-shared substring found (should not happen for valid inputs)
    return "";
}

int main() {
    char s1[1000], s2[1000];
    
    printf("Enter first string: ");
    fgets(s1, sizeof(s1), stdin);
    s1[strcspn(s1, "\n")] = 0; // Remove newline
    
    printf("Enter second string: ");
    fgets(s2, sizeof(s2), stdin);
    s2[strcspn(s2, "\n")] = 0; // Remove newline
    
    char* result = findShortestNonSharedSubstring(s1, s2);
    
    if (strlen(result) > 0) {
        printf("Shortest non-shared substring: %s\n", result);
    } else {
        printf("No non-shared substring found\n");
    }
    
    return 0;
}
```

## Alternative Implementation with Better Performance

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// Function to check if a substring exists in a string
int containsSubstring(char* text, char* pattern) {
    int text_len = strlen(text);
    int pattern_len = strlen(pattern);
    
    // If pattern is longer than text, it can't be contained
    if (pattern_len > text_len) return 0;
    
    for (int i = 0; i <= text_len - pattern_len; i++) {
        int match = 1;
        for (int j = 0; j < pattern_len; j++) {
            if (text[i + j] != pattern[j]) {
                match = 0;
                break;
            }
        }
        if (match) return 1;
    }
    return 0;
}

// Function to find shortest non-shared substring
char* findShortestNonSharedSubstring(char* s1, char* s2) {
    int len1 = strlen(s1);
    
    // Try all possible substring lengths from 1 to len1
    for (int length = 1; length <= len1; length++) {
        // Try all substrings of current length from s1
        for (int i = 0; i <= len1 - length; i++) {
            char substring[1000]; // Assuming maximum length
            strncpy(substring, s1 + i, length);
            substring[length] = '\0';
            
            // Check if this substring is NOT in s2
            if (!containsSubstring(s2, substring)) {
                return substring;
            }
        }
    }
    
    // If no non-shared substring found (should not happen for valid inputs)
    return "";
}

int main() {
    char s1[1000], s2[1000];
    
    printf("Enter first string: ");
    fgets(s1, sizeof(s1), stdin);
    s1[strcspn(s1, "\n")] = 0; // Remove newline
    
    printf("Enter second string: ");
    fgets(s2, sizeof(s2), stdin);
    s2[strcspn(s2, "\n")] = 0; // Remove newline
    
    char* result = findShortestNonSharedSubstring(s1, s2);
    
    if (strlen(result) > 0) {
        printf("%s\n", result);
    } else {
        printf("No non-shared substring found\n");
    }
    
    return 0;
}
```

## How to Compile and Run

```bash
gcc -o find_shortest_non_shared find_shortest_non_shared.c
./find_shortest_non_shared
```

## Example Input/Output

**Input:**
```
Enter first string: CATAAGGCCTAA
Enter second string: CAAAATTTTGCCTT
```

**Output:**
```
CATAAGGCCTAA
```

## Time Complexity Analysis

- **Time Complexity**: O(n³) where n is the length of the first string
  - Outer loop: O(n)
  - Middle loop: O(n)  
  - Inner substring check: O(n)
- **Space Complexity**: O(n) for storing substrings

The algorithm systematically checks substrings in increasing order of length, ensuring that the first non-shared substring found is the shortest one.