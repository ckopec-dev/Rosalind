# Rosalind Problem: Calculating Protein Mass (C# Solution)

## Problem Description
Given a protein string of length at most 1000 aa, return the total weight of the protein.

## Solution

```csharp
using System;
using System.Collections.Generic;
using System.IO;

public class ProteinMassCalculator
{
    public static void Main()
    {
        // Read input from file (assuming input.txt contains the protein string)
        string protein = File.ReadAllText("input.txt").Trim();
        
        double totalMass = CalculateProteinMass(protein);
        
        Console.WriteLine(totalMass.ToString("F3"));
    }
    
    public static double CalculateProteinMass(string protein)
    {
        // Dictionary mapping amino acids to their masses
        Dictionary<char, double> massTable = new Dictionary<char, double>
        {
            {'A', 71.03711},
            {'C', 103.00919},
            {'D', 115.02694},
            {'E', 129.04259},
            {'F', 147.06841},
            {'G', 57.02137},
            {'H', 137.05891},
            {'I', 113.08406},
            {'K', 128.09496},
            {'L', 113.08406},
            {'M', 131.04049},
            {'N', 114.04293},
            {'P', 97.05276},
            {'Q', 128.05858},
            {'R', 156.10111},
            {'S', 87.03203},
            {'T', 101.04768},
            {'V', 99.06841},
            {'W', 186.07931},
            {'Y', 163.06333}
        };
        
        double totalMass = 0;
        
        foreach (char aminoAcid in protein)
        {
            if (massTable.ContainsKey(aminoAcid))
            {
                totalMass += massTable[aminoAcid];
            }
            else
            {
                throw new ArgumentException($"Unknown amino acid: {aminoAcid}");
            }
        }
        
        return totalMass;
    }
}
```

## Explanation

1. **Input Reading**: The program reads the protein string from a file called "input.txt"
2. **Mass Table**: A dictionary maps each amino acid character to its precise mass value
3. **Calculation**: For each amino acid in the protein string, we look up its mass and add it to the total
4. **Output**: The result is printed with 3 decimal places as required

## Sample Input/Output

**Input:**
```
SKADYEK
```

**Output:**
```
821.392
```

## Key Points

- The mass values are taken from the standard amino acid mass table
- The solution handles strings of length up to 1000 amino acids
- Output is formatted to 3 decimal places as required by Rosalind
- Error handling is included for unknown amino acids
- Uses `double` precision for accurate mass calculations

This solution efficiently calculates the total molecular weight of a protein sequence by summing the individual masses of all amino acids in the sequence.