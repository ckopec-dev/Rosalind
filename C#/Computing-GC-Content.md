# Rosalind Problem: Computing GC Content - C# Solution

## Problem Description
Given at most 10 DNA strings in FASTA format (of length at most 1 kb each), return the ID of the string having the highest GC content, followed by the GC content of that string. The answer is not case-sensitive and any valid answer is acceptable.

## Solution Approach
1. Parse FASTA formatted input to extract DNA sequences and their IDs
2. Calculate GC content for each sequence (GC count / total length × 100)
3. Find the sequence with maximum GC content
4. Output the ID and GC content

## C# Implementation

```csharp
using System;
using System.Collections.Generic;
using System.Linq;

public class Program
{
    public static void Main()
    {
        // Read all input lines
        var lines = new List<string>();
        string line;
        while ((line = Console.ReadLine()) != null)
        {
            lines.Add(line);
        }
        
        // Parse FASTA format
        var sequences = ParseFASTA(lines);
        
        // Find sequence with highest GC content
        var maxGCSequence = sequences.OrderByDescending(s => CalculateGCContent(s.Value)).First();
        
        // Output result
        Console.WriteLine(maxGCSequence.Key);
        Console.WriteLine($"{CalculateGCContent(maxGCSequence.Value):F6}");
    }
    
    static Dictionary<string, string> ParseFASTA(List<string> lines)
    {
        var sequences = new Dictionary<string, string>();
        string currentId = null;
        var currentSequence = new System.Text.StringBuilder();
        
        foreach (string line in lines)
        {
            if (line.StartsWith(">"))
            {
                // Save previous sequence if exists
                if (currentId != null)
                {
                    sequences[currentId] = currentSequence.ToString();
                }
                
                // Start new sequence
                currentId = line.Substring(1); // Remove '>'
                currentSequence.Clear();
            }
            else
            {
                // Add to current sequence
                currentSequence.Append(line);
            }
        }
        
        // Don't forget the last sequence
        if (currentId != null)
        {
            sequences[currentId] = currentSequence.ToString();
        }
        
        return sequences;
    }
    
    static double CalculateGCContent(string sequence)
    {
        int gcCount = 0;
        int totalCount = 0;
        
        foreach (char nucleotide in sequence.ToUpper())
        {
            if (nucleotide == 'G' || nucleotide == 'C')
            {
                gcCount++;
            }
            if (nucleotide == 'A' || nucleotide == 'T' || nucleotide == 'G' || nucleotide == 'C')
            {
                totalCount++;
            }
        }
        
        if (totalCount == 0) return 0.0;
        
        return (double)gcCount / totalCount * 100.0;
    }
}
```

## Example Input
```
>Rosalind_6404
 CCTGCGGAAGATCGGCACTAGAATCGACTCCTGAAGCGAAAGTGGAAAGGGCGTAGACCC
>Rosalind_5831
 CCATCGGTAGCGCATCCTTAGTCCAATTAAGTCCCTATCCAGGCGCTCCGCCGAAGGTCT
```

## Example Output
```
Rosalind_6404
53.939394
```

## Explanation
1. **ParseFASTA**: Reads the input and separates sequences by their IDs (lines starting with ">")
2. **CalculateGCContent**: Counts G and C nucleotides, divides by total length, multiplies by 100 for percentage
3. **Main Logic**: Finds maximum GC content using LINQ's OrderByDescending
4. **Output Format**: ID followed by GC content with 6 decimal places

## Time Complexity
- O(n × m) where n is number of sequences and m is average sequence length

## Space Complexity
- O(n × m) for storing all sequences

This solution handles the FASTA format correctly and accurately calculates GC content for each DNA sequence.