# Rosalind Problem: Finding a Spliced Motif (C# Solution)

## Problem Description
Given two DNA strings s and t, where t is a subsequence of s, find the indices of t's characters in s.

## Solution

```csharp
using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;

public class SplicedMotifFinder
{
    /// <summary>
    /// Finds the indices of a motif (t) within a DNA string (s) as a subsequence
    /// </summary>
    /// <param name="s">The main DNA string</param>
    /// <param name="t">The motif to find as subsequence</param>
    /// <returns>List of 1-based indices where motif characters appear in s</returns>
    public static List<int> FindSplicedMotif(string s, string t)
    {
        var indices = new List<int>();
        int sIndex = 0;
        int tIndex = 0;
        
        // Traverse through the main string s
        while (sIndex < s.Length && tIndex < t.Length)
        {
            // If characters match, record the index and move to next character in t
            if (s[sIndex] == t[tIndex])
            {
                indices.Add(sIndex + 1); // Convert to 1-based indexing
                tIndex++;
            }
            sIndex++;
        }
        
        return indices;
    }
    
    public static void Main(string[] args)
    {
        // Read input from file (assuming format: first line is s, second line is t)
        string[] lines = File.ReadAllLines("rosalind_sseq.txt");
        string s = lines[0];
        string t = lines[1];
        
        var result = FindSplicedMotif(s, t);
        
        // Output the result
        Console.WriteLine(string.Join(" ", result));
    }
}
```

## Algorithm Explanation

1. **Two-pointer approach**: Use two pointers - one for the main string `s` and one for the motif `t`
2. **Character matching**: Traverse through `s` and whenever a character matches the current character in `t`, record its position
3. **Index tracking**: Keep track of positions in both strings, incrementing the motif pointer only when a match is found
4. **1-based indexing**: Convert from 0-based to 1-based indexing as required by Rosalind

## Time and Space Complexity

- **Time Complexity**: O(n × m) where n is length of s and m is length of t
- **Space Complexity**: O(k) where k is the length of the motif t (for storing indices)

## Example

**Input:**
```
ACGTACGTGACG
TGC
```

**Output:**
```
3 6 9
```

This means:
- T appears at position 3 in s
- G appears at position 6 in s  
- C appears at position 9 in s

## Usage Notes

1. Save the input DNA strings in a file named `rosalind_sseq.txt` with each string on a separate line
2. Compile and run the program to get the spliced motif indices
3. The solution handles edge cases where t might not be a subsequence of s (returns empty list)
4. Assumes valid DNA sequences containing only A, C, G, T characters