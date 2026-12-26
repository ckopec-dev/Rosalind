# Rosalind Problem: Consensus and Profile (Consensus_and_Profile)

## Problem Description

Given: A collection of at most 10 DNA strings of equal length in FASTA format.

Return: A consensus string and profile matrix for the collection. The consensus string is formed by taking the most frequent nucleotide at each position, with ties broken lexicographically (A < C < G < T).

## Solution

```csharp
using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;

public class ConsensusProfile
{
    public static void Main()
    {
        // Read input from file or console
        string[] lines = File.ReadAllLines("rosalind_cons.txt");
        // Or for testing with console input:
        // string[] lines = Console.In.ReadToEnd().Split(new[] { '\n' }, StringSplitOptions.RemoveEmptyEntries);
        
        var sequences = ParseFASTA(lines);
        var result = ComputeConsensusAndProfile(sequences);
        
        Console.WriteLine(result.consensus);
        Console.WriteLine(result.profile);
    }
    
    public static (string consensus, string profile) ComputeConsensusAndProfile(List<string> sequences)
    {
        if (sequences == null || sequences.Count == 0)
            throw new ArgumentException("No sequences provided");
            
        int length = sequences[0].Length;
        int[] aCount = new int[length];
        int[] cCount = new int[length];
        int[] gCount = new int[length];
        int[] tCount = new int[length];
        
        // Count nucleotides at each position
        foreach (string sequence in sequences)
        {
            for (int i = 0; i < length; i++)
            {
                char nucleotide = sequence[i];
                switch (nucleotide)
                {
                    case 'A':
                        aCount[i]++;
                        break;
                    case 'C':
                        cCount[i]++;
                        break;
                    case 'G':
                        gCount[i]++;
                        break;
                    case 'T':
                        tCount[i]++;
                        break;
                }
            }
        }
        
        // Build consensus string
        StringBuilder consensus = new StringBuilder();
        for (int i = 0; i < length; i++)
        {
            int maxCount = Math.Max(Math.Max(aCount[i], cCount[i]), Math.Max(gCount[i], tCount[i]));
            
            if (aCount[i] == maxCount)
                consensus.Append('A');
            else if (cCount[i] == maxCount)
                consensus.Append('C');
            else if (gCount[i] == maxCount)
                consensus.Append('G');
            else
                consensus.Append('T');
        }
        
        // Build profile string
        StringBuilder profile = new StringBuilder();
        profile.AppendLine($"A: {string.Join(" ", aCount)}");
        profile.AppendLine($"C: {string.Join(" ", cCount)}");
        profile.AppendLine($"G: {string.Join(" ", gCount)}");
        profile.AppendLine($"T: {string.Join(" ", tCount)}");
        
        return (consensus.ToString(), profile.ToString());
    }
    
    public static List<string> ParseFASTA(string[] lines)
    {
        var sequences = new List<string>();
        StringBuilder currentSequence = new StringBuilder();
        
        foreach (string line in lines)
        {
            if (line.StartsWith(">"))
            {
                if (currentSequence.Length > 0)
                {
                    sequences.Add(currentSequence.ToString());
                    currentSequence.Clear();
                }
            }
            else
            {
                currentSequence.Append(line.Trim());
            }
        }
        
        // Add the last sequence
        if (currentSequence.Length > 0)
        {
            sequences.Add(currentSequence.ToString());
        }
        
        return sequences;
    }
}
```

## Alternative Implementation Using Dictionary

```csharp
using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Text;

public class ConsensusProfileAlternative
{
    public static void Main()
    {
        string[] lines = File.ReadAllLines("rosalind_cons.txt");
        var sequences = ParseFASTA(lines);
        var result = ComputeConsensusAndProfile(sequences);
        
        Console.WriteLine(result.consensus);
        Console.WriteLine(result.profile);
    }
    
    public static (string consensus, string profile) ComputeConsensusAndProfile(List<string> sequences)
    {
        if (sequences == null || sequences.Count == 0)
            throw new ArgumentException("No sequences provided");
            
        int length = sequences[0].Length;
        var profileMatrix = new Dictionary<char, int[]>[length];
        
        // Initialize profile matrix
        for (int i = 0; i < length; i++)
        {
            profileMatrix[i] = new Dictionary<char, int>
            {
                {'A', 0},
                {'C', 0},
                {'G', 0},
                {'T', 0}
            };
        }
        
        // Count nucleotides at each position
        foreach (string sequence in sequences)
        {
            for (int i = 0; i < length; i++)
            {
                char nucleotide = sequence[i];
                profileMatrix[i][nucleotide]++;
            }
        }
        
        // Build consensus string
        StringBuilder consensus = new StringBuilder();
        for (int i = 0; i < length; i++)
        {
            var counts = profileMatrix[i];
            char mostFrequent = 'A';
            int maxCount = counts['A'];
            
            if (counts['C'] > maxCount)
            {
                maxCount = counts['C'];
                mostFrequent = 'C';
            }
            if (counts['G'] > maxCount)
            {
                maxCount = counts['G'];
                mostFrequent = 'G';
            }
            if (counts['T'] > maxCount)
            {
                maxCount = counts['T'];
                mostFrequent = 'T';
            }
            
            consensus.Append(mostFrequent);
        }
        
        // Build profile string
        StringBuilder profile = new StringBuilder();
        profile.AppendLine($"A: {string.Join(" ", profileMatrix.Select(p => p['A']))}");
        profile.AppendLine($"C: {string.Join(" ", profileMatrix.Select(p => p['C']))}");
        profile.AppendLine($"G: {string.Join(" ", profileMatrix.Select(p => p['G']))}");
        profile.AppendLine($"T: {string.Join(" ", profileMatrix.Select(p => p['T']))}");
        
        return (consensus.ToString(), profile.ToString());
    }
    
    public static List<string> ParseFASTA(string[] lines)
    {
        var sequences = new List<string>();
        StringBuilder currentSequence = new StringBuilder();
        
        foreach (string line in lines)
        {
            if (line.StartsWith(">"))
            {
                if (currentSequence.Length > 0)
                {
                    sequences.Add(currentSequence.ToString());
                    currentSequence.Clear();
                }
            }
            else
            {
                currentSequence.Append(line.Trim());
            }
        }
        
        // Add the last sequence
        if (currentSequence.Length > 0)
        {
            sequences.Add(currentSequence.ToString());
        }
        
        return sequences;
    }
}
```

## Sample Input

```
>Rosalind_1
ATCCAGCT
>Rosalind_2
GGGCAACT
>Rosalind_3
ATGGATCT
>Rosalind_4
AAGCAACC
>Rosalind_5
TTGGAACT
>Rosalind_6
ATGCCATT
>Rosalind_7
ATGGCACT
```

## Sample Output

```
ATGCAACT
A: 5 1 0 0 5 5 0 0
C: 0 0 1 4 2 0 6 1
G: 1 1 6 3 0 1 0 0
T: 1 5 0 0 0 1 1 6
```

## Explanation

1. **Input Parsing**: The program parses FASTA format input to extract DNA sequences
2. **Profile Matrix Construction**: For each position in the sequences, we count occurrences of A, C, G, T
3. **Consensus String**: At each position, we select the nucleotide with maximum count (with lexicographical tie-breaking)
4. **Output Format**: The consensus string followed by the profile matrix in the required format

The time complexity is O(N×M) where N is the number of sequences and M is the length of each sequence. The space complexity is O(M) for storing the profile matrix.