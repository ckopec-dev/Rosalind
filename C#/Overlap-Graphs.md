# Rosalind Problem: Overlap Graphs (Overlap_Graphs)

## Problem Description
Given a collection of DNA strings, construct a directed graph where each string is a node, and there's a directed edge from string A to string B if the suffix of A (with length k) matches the prefix of B (with length k).

## Solution in C#

```csharp
using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;

public class OverlapGraphs
{
    public static void Main(string[] args)
    {
        // Read input from file
        string inputFile = "rosalind_grph.txt";
        string[] lines = File.ReadAllLines(inputFile);
        
        // Parse FASTA format data
        Dictionary<string, string> sequences = ParseFASTA(lines);
        
        // Find overlaps with k=3
        int k = 3;
        var overlaps = FindOverlaps(sequences, k);
        
        // Output results
        foreach (var overlap in overlaps)
        {
            Console.WriteLine($"{overlap.Key} {overlap.Value}");
        }
    }
    
    /// <summary>
    /// Parse FASTA formatted data into dictionary of sequence names and DNA strings
    /// </summary>
    public static Dictionary<string, string> ParseFASTA(string[] lines)
    {
        var sequences = new Dictionary<string, string>();
        string currentName = "";
        var currentSequence = new List<string>();
        
        foreach (string line in lines)
        {
            if (line.StartsWith(">"))
            {
                // Save previous sequence if exists
                if (!string.IsNullOrEmpty(currentName))
                {
                    sequences[currentName] = string.Join("", currentSequence);
                }
                
                // Start new sequence
                currentName = line.Substring(1).Trim();
                currentSequence.Clear();
            }
            else
            {
                currentSequence.Add(line.Trim());
            }
        }
        
        // Don't forget the last sequence
        if (!string.IsNullOrEmpty(currentName))
        {
            sequences[currentName] = string.Join("", currentSequence);
        }
        
        return sequences;
    }
    
    /// <summary>
    /// Find all overlaps between DNA sequences with k-length suffix/prefix matching
    /// </summary>
    public static List<KeyValuePair<string, string>> FindOverlaps(
        Dictionary<string, string> sequences, int k)
    {
        var overlaps = new List<KeyValuePair<string, string>>();
        
        // For each sequence
        foreach (var seq1 in sequences)
        {
            string name1 = seq1.Key;
            string dna1 = seq1.Value;
            
            // Get the suffix of length k
            if (dna1.Length < k) continue;
            string suffix = dna1.Substring(dna1.Length - k);
            
            // Compare with all other sequences
            foreach (var seq2 in sequences)
            {
                string name2 = seq2.Key;
                string dna2 = seq2.Value;
                
                // Skip if it's the same sequence
                if (name1 == name2) continue;
                
                // Get the prefix of length k
                if (dna2.Length < k) continue;
                string prefix = dna2.Substring(0, k);
                
                // Check if suffix matches prefix
                if (suffix == prefix)
                {
                    overlaps.Add(new KeyValuePair<string, string>(name1, name2));
                }
            }
        }
        
        return overlaps;
    }
}
```

## Input Format

The input file should be in FASTA format with the following structure:
```
>Rosalind_0498
AAATAAA
>Rosalind_2391
AAATTTT
>Rosalind_2323
TTTTCCC
>Rosalind_0442
AAATCCC
>Rosalind_5013
GGGTGGG
```

## Output Format

The output should be pairs of sequence names where the suffix of the first matches the prefix of the second:
```
Rosalind_0498 Rosalind_2391
Rosalind_0498 Rosalind_0442
Rosalind_2391 Rosalind_5013
```

## Algorithm Explanation

1. **Parse FASTA**: Read the input file and parse it into a dictionary where keys are sequence names and values are DNA sequences.

2. **Find Overlaps**: For each sequence, extract its suffix of length k (where k=3) and compare it with the prefix of all other sequences.

3. **Match Check**: If a suffix matches a prefix, add the pair to the results list.

4. **Output Results**: Print all matching pairs in the required format.

## Time Complexity
- O(n² × k) where n is the number of sequences and k is the overlap length
- Space complexity: O(n × m) where m is the average sequence length

This solution efficiently handles the overlap graph problem by systematically checking all possible overlaps between sequences with a specified overlap length.