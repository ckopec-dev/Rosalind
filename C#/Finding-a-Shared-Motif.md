# Rosalind Problem: Finding a Shared Motif (C# Solution)

## Problem Description
Given a collection of DNA strings, find the longest common substring that appears in all of them.

## Approach
1. Start with the shortest string as our candidate motif
2. Check if this string exists in all other strings
3. If not found, remove one character from the end and try again
4. Continue until we find a common motif or exhaust possibilities

## C# Solution

```csharp
using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;

public class SharedMotifSolver
{
    public static string FindLongestSharedMotif(List<string> sequences)
    {
        if (sequences == null || sequences.Count == 0)
            return "";
            
        if (sequences.Count == 1)
            return sequences[0];
            
        // Find the shortest sequence to minimize search space
        string shortest = sequences.OrderBy(s => s.Length).First();
        
        // Try all possible substrings of the shortest sequence, from longest to shortest
        for (int length = shortest.Length; length > 0; length--)
        {
            for (int start = 0; start <= shortest.Length - length; start++)
            {
                string motif = shortest.Substring(start, length);
                
                // Check if this motif is present in all sequences
                bool isShared = sequences.All(seq => seq.Contains(motif));
                
                if (isShared)
                    return motif;
            }
        }
        
        return "";
    }
    
    public static void Main(string[] args)
    {
        // Example input - you would read from file for actual Rosalind problems
        List<string> sequences = new List<string>
        {
            "GATTACA",
            "TAGACCA",
            "ATACA"
        };
        
        string result = FindLongestSharedMotif(sequences);
        Console.WriteLine($"Longest shared motif: {result}");
        
        // For Rosalind input format (FASTA format)
        // You would parse the FASTA file like this:
        /*
        List<string> fastaSequences = ParseFastaFile("rosalind_lcsm.txt");
        string result = FindLongestSharedMotif(fastaSequences);
        Console.WriteLine(result);
        */
    }
    
    // Helper method to parse FASTA format (if needed)
    public static List<string> ParseFastaFile(string filename)
    {
        List<string> sequences = new List<string>();
        List<string> currentSequence = new List<string>();
        
        foreach (string line in File.ReadLines(filename))
        {
            if (line.StartsWith(">"))
            {
                if (currentSequence.Count > 0)
                {
                    sequences.Add(string.Join("", currentSequence));
                    currentSequence.Clear();
                }
            }
            else
            {
                currentSequence.Add(line.Trim());
            }
        }
        
        // Add the last sequence
        if (currentSequence.Count > 0)
        {
            sequences.Add(string.Join("", currentSequence));
        }
        
        return sequences;
    }
}
```

## Optimized Version (More Efficient)

For better performance with larger inputs:

```csharp
using System;
using System.Collections.Generic;
using System.Linq;

public class OptimizedSharedMotifSolver
{
    public static string FindLongestSharedMotif(List<string> sequences)
    {
        if (sequences == null || sequences.Count == 0)
            return "";
            
        if (sequences.Count == 1)
            return sequences[0];
            
        // Find the shortest sequence to minimize search space
        string shortest = sequences.OrderBy(s => s.Length).First();
        
        // Generate all substrings of the shortest sequence, ordered by length (descending)
        var substrings = new List<string>();
        for (int length = shortest.Length; length > 0; length--)
        {
            for (int start = 0; start <= shortest.Length - length; start++)
            {
                substrings.Add(shortest.Substring(start, length));
            }
        }
        
        // Check each substring from longest to shortest
        foreach (string motif in substrings)
        {
            if (sequences.All(seq => seq.Contains(motif)))
                return motif;
        }
        
        return "";
    }
}
```

## Example Usage

```csharp
// Test with sample data
List<string> testSequences = new List<string>
{
    "CAGTATG",
    "GACATCG",
    "TCGCGCA"
};

string result = SharedMotifSolver.FindLongestSharedMotif(testSequences);
Console.WriteLine(result); // Should output the longest shared motif
```

## Time Complexity
- **Time**: O(n × m²) where n is the number of sequences and m is the length of the shortest sequence
- **Space**: O(m²) for storing substrings

## Key Points
1. Start with the shortest sequence to minimize search space
2. Check substrings from longest to shortest to find the longest shared motif first
3. Use `All()` method to efficiently check if a motif exists in all sequences
4. Handle edge cases like empty inputs or single sequence

This solution efficiently finds the longest common substring that appears in all given DNA sequences, which is exactly what the Rosalind problem "Finding a Shared Motif" requires.