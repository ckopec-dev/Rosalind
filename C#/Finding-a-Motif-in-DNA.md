# Finding a Motif in DNA - Rosalind Problem Solution in C#

## Problem Description
Given two DNA strings s and t, find all locations of t as a substring of s.

## Solution

```csharp
using System;
using System.Collections.Generic;
using System.IO;

public class Program
{
    public static void Main()
    {
        // Read input from file (assuming input.txt contains the DNA sequences)
        string[] lines = File.ReadAllLines("input.txt");
        string s = lines[0];  // DNA sequence
        string t = lines[1];  // Motif to find
        
        // Find all occurrences of motif t in sequence s
        List<int> positions = FindMotifPositions(s, t);
        
        // Output results (1-indexed positions)
        Console.WriteLine(string.Join(" ", positions));
    }
    
    public static List<int> FindMotifPositions(string sequence, string motif)
    {
        List<int> positions = new List<int>();
        
        // Handle edge cases
        if (string.IsNullOrEmpty(sequence) || string.IsNullOrEmpty(motif))
            return positions;
            
        if (motif.Length > sequence.Length)
            return positions;
        
        // Search for motif in sequence
        for (int i = 0; i <= sequence.Length - motif.Length; i++)
        {
            // Check if motif matches at position i
            if (sequence.Substring(i, motif.Length) == motif)
            {
                // Add 1 to convert from 0-indexed to 1-indexed
                positions.Add(i + 1);
            }
        }
        
        return positions;
    }
}
```

## Alternative Implementation Using String.IndexOf

```csharp
using System;
using System.Collections.Generic;
using System.IO;

public class Program
{
    public static void Main()
    {
        // Read input from file
        string[] lines = File.ReadAllLines("input.txt");
        string s = lines[0];  // DNA sequence
        string t = lines[1];  // Motif to find
        
        // Find all occurrences of motif t in sequence s
        List<int> positions = FindMotifPositions(s, t);
        
        // Output results (1-indexed positions)
        Console.WriteLine(string.Join(" ", positions));
    }
    
    public static List<int> FindMotifPositions(string sequence, string motif)
    {
        List<int> positions = new List<int>();
        
        // Handle edge cases
        if (string.IsNullOrEmpty(sequence) || string.IsNullOrEmpty(motif))
            return positions;
            
        if (motif.Length > sequence.Length)
            return positions;
        
        int startIndex = 0;
        
        // Keep searching for motif starting from each position
        while (startIndex <= sequence.Length - motif.Length)
        {
            int foundIndex = sequence.IndexOf(motif, startIndex);
            
            // If motif not found, break
            if (foundIndex == -1)
                break;
                
            // Add 1 to convert from 0-indexed to 1-indexed
            positions.Add(foundIndex + 1);
            
            // Start searching from next position
            startIndex = foundIndex + 1;
        }
        
        return positions;
    }
}
```

## Example Input/Output

**Input file (input.txt):**
```
GATATATGCATATACTT
ATAT
```

**Expected Output:**
```
2 4 10
```

## Explanation

1. **Problem**: Find all starting positions where motif "ATAT" appears in sequence "GATATATGCATATACTT"
2. **Approach**: 
   - Iterate through the DNA sequence
   - At each position, check if the substring matches the motif
   - Return all 1-indexed positions where matches occur
3. **Time Complexity**: O(n×m) where n is sequence length and m is motif length
4. **Space Complexity**: O(k) where k is number of matches

## Test Case Verification

For the example:
- Position 2: "ATAT" matches (G**ATAT**ATGCATATACTT)
- Position 4: "ATAT" matches (GAT**ATAT**GCATATACTT)  
- Position 10: "ATAT" matches (GATATATGCAT**ATAC**TT)

The solution correctly identifies all three positions and outputs them as 1-indexed values.