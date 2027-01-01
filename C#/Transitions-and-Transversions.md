# Rosalind Problem: Transitions and Transversions

## Problem Description
Given two DNA strings s and t of equal length, return the transition/transversion ratio.

A transition is a point mutation that changes a purine (A or G) to another purine, or a pyrimidine (C or T) to another pyrimidine. A transversion is a point mutation that changes a purine to a pyrimidine or vice versa.

## Solution in C#

```csharp
using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;

public class TransitionsTransversions
{
    public static void Main(string[] args)
    {
        // Read input from file
        string[] lines = File.ReadAllLines("rosalind_tran.txt");
        
        // Parse the DNA sequences
        List<string> sequences = new List<string>();
        string currentSequence = "";
        
        foreach (string line in lines)
        {
            if (line.StartsWith(">"))
            {
                if (!string.IsNullOrEmpty(currentSequence))
                {
                    sequences.Add(currentSequence);
                }
                currentSequence = "";
            }
            else
            {
                currentSequence += line;
            }
        }
        
        if (!string.IsNullOrEmpty(currentSequence))
        {
            sequences.Add(currentSequence);
        }
        
        string s = sequences[0];
        string t = sequences[1];
        
        // Calculate transition/transversion ratio
        double ratio = CalculateTransitionTransversionRatio(s, t);
        
        Console.WriteLine(ratio.ToString("F10"));
    }
    
    public static double CalculateTransitionTransversionRatio(string s, string t)
    {
        int transitions = 0;
        int transversions = 0;
        
        // Define purines and pyrimidines
        HashSet<char> purines = new HashSet<char> { 'A', 'G' };
        HashSet<char> pyrimidines = new HashSet<char> { 'C', 'T' };
        
        for (int i = 0; i < s.Length; i++)
        {
            char nucleotide1 = s[i];
            char nucleotide2 = t[i];
            
            // Skip if either nucleotide is ambiguous
            if (nucleotide1 == 'N' || nucleotide2 == 'N')
                continue;
                
            // Check if they are different
            if (nucleotide1 != nucleotide2)
            {
                // Check if it's a transition (purine to purine or pyrimidine to pyrimidine)
                if ((purines.Contains(nucleotide1) && purines.Contains(nucleotide2)) ||
                    (pyrimidines.Contains(nucleotide1) && pyrimidines.Contains(nucleotide2)))
                {
                    transitions++;
                }
                else
                {
                    transversions++;
                }
            }
        }
        
        // Handle case where there are no transversions
        if (transversions == 0)
            return 0.0;
            
        return (double)transitions / transversions;
    }
}
```

## Alternative Cleaner Implementation

```csharp
using System;
using System.Collections.Generic;
using System.IO;

public class RosalindTran
{
    public static void Main()
    {
        string[] lines = File.ReadAllLines("rosalind_tran.txt");
        
        // Parse sequences (assuming two sequences in FASTA format)
        List<string> sequences = new List<string>();
        string currentSequence = "";
        
        foreach (string line in lines)
        {
            if (line.StartsWith(">"))
            {
                if (!string.IsNullOrEmpty(currentSequence))
                    sequences.Add(currentSequence);
                currentSequence = "";
            }
            else
            {
                currentSequence += line;
            }
        }
        
        if (!string.IsNullOrEmpty(currentSequence))
            sequences.Add(currentSequence);
            
        string s = sequences[0];
        string t = sequences[1];
        
        double result = CalculateRatio(s, t);
        Console.WriteLine(result.ToString("F10"));
    }
    
    public static double CalculateRatio(string s, string t)
    {
        int transitions = 0;
        int transversions = 0;
        
        HashSet<char> purines = new HashSet<char> { 'A', 'G' };
        HashSet<char> pyrimidines = new HashSet<char> { 'C', 'T' };
        
        for (int i = 0; i < s.Length; i++)
        {
            if (s[i] != t[i])
            {
                // Check if transition
                if ((purines.Contains(s[i]) && purines.Contains(t[i])) ||
                    (pyrimidines.Contains(s[i]) && pyrimidines.Contains(t[i])))
                {
                    transitions++;
                }
                else
                {
                    transversions++;
                }
            }
        }
        
        return transversions == 0 ? 0.0 : (double)transitions / transversions;
    }
}
```

## Key Points

1. **Transitions**: A↔G or C↔T (purine to purine, pyrimidine to pyrimidine)
2. **Transversions**: A↔C, A↔T, G↔C, G↔T (purine to pyrimidine, vice versa)
3. **Input Format**: Two DNA sequences of equal length in FASTA format
4. **Output**: The ratio of transitions to transversions as a decimal number

## Example

For input:
```
>Rosalind_0209
GCAACGCACAACGAAAACCCTTAGGGACTGGAGTGTGGAAATTCGTGCGTGTGGCCATAG
>Rosalind_2200
TTTAGGGACACAGTTATCGTGTGTGGATCCACCGTGCGTGTGGCCATAG
```

The program would count transitions vs transversions and output the ratio.

## Time Complexity
O(n) where n is the length of the DNA sequences

## Space Complexity
O(1) additional space (excluding input storage)