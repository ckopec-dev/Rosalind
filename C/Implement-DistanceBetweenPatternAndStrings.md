# Rosalind Problem: Implement DistanceBetweenPatternAndStrings

## Problem Description
The distance between a pattern and a set of strings is the sum of distances between the pattern and each string in the set.

## Solution in C

```c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>

// Function to calculate Hamming distance between two strings
int hamming_distance(char* str1, char* str2, int length) {
    int distance = 0;
    for (int i = 0; i < length; i++) {
        if (str1[i] != str2[i]) {
            distance++;
        }
    }
    return distance;
}

// Function to find minimum Hamming distance between pattern and substring of text
int min_hamming_distance(char* pattern, char* text, int pattern_length, int text_length) {
    int min_dist = INT_MAX;
    
    // Check all possible substrings of text with length equal to pattern
    for (int i = 0; i <= text_length - pattern_length; i++) {
        char substring[1000]; // Assuming max length is 1000
        strncpy(substring, text + i, pattern_length);
        substring[pattern_length] = '\0';
        
        int dist = hamming_distance(pattern, substring, pattern_length);
        if (dist < min_dist) {
            min_dist = dist;
        }
    }
    
    return min_dist;
}

// Function to calculate distance between pattern and collection of strings
int distance_between_pattern_and_strings(char* pattern, char** strings, int num_strings, int pattern_length) {
    int total_distance = 0;
    
    for (int i = 0; i < num_strings; i++) {
        int text_length = strlen(strings[i]);
        int min_dist = min_hamming_distance(pattern, strings[i], pattern_length, text_length);
        total_distance += min_dist;
    }
    
    return total_distance;
}

int main() {
    // Example usage
    char pattern[] = "AAA";
    char* strings[] = {"TTACCTTAAC", "GATATCTGTC", "ACGGCGTTCG", "CCCTAAAGAG"};
    int num_strings = 4;
    int pattern_length = strlen(pattern);
    
    int result = distance_between_pattern_and_strings(pattern, strings, num_strings, pattern_length);
    printf("Distance: %d\n", result);
    
    return 0;
}
```

## Explanation

1. **hamming_distance**: Calculates the Hamming distance between two strings of equal length by counting differing positions.

2. **min_hamming_distance**: Finds the minimum Hamming distance between the pattern and all possible substrings of a given text string that have the same length as the pattern.

3. **distance_between_pattern_and_strings**: Computes the total distance by summing up the minimum distances for each string in the collection.

## Key Points

- The algorithm finds the minimum Hamming distance between the pattern and each string in the dataset
- For each string, it checks all possible substrings of the same length as the pattern
- The final result is the sum of all minimum distances

## Time Complexity
O(n × m × k) where:
- n = number of strings
- m = average length of strings  
- k = length of pattern

This solution handles the core requirements of the Rosalind problem efficiently.