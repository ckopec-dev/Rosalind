# Rosalind Problem: Compute the Squared Error Distortion

## Problem Description
Given a set of data points and a set of centers, compute the squared error distortion, which is the sum of squared distances from each data point to its nearest center.

## Solution in C

```c
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

// Function to calculate Euclidean distance between two points
double euclidean_distance(double *point1, double *point2, int dimensions) {
    double sum = 0.0;
    for (int i = 0; i < dimensions; i++) {
        double diff = point1[i] - point2[i];
        sum += diff * diff;
    }
    return sqrt(sum);
}

// Function to find the index of the nearest center
int find_nearest_center(double *point, double **centers, int num_centers, int dimensions) {
    double min_distance = euclidean_distance(point, centers[0], dimensions);
    int nearest_index = 0;
    
    for (int i = 1; i < num_centers; i++) {
        double distance = euclidean_distance(point, centers[i], dimensions);
        if (distance < min_distance) {
            min_distance = distance;
            nearest_index = i;
        }
    }
    return nearest_index;
}

// Function to compute squared error distortion
double compute_squared_error_distortion(double **data_points, double **centers, 
                                       int num_points, int num_centers, int dimensions) {
    double total_error = 0.0;
    
    for (int i = 0; i < num_points; i++) {
        int nearest_center = find_nearest_center(data_points[i], centers, num_centers, dimensions);
        double distance = euclidean_distance(data_points[i], centers[nearest_center], dimensions);
        total_error += distance * distance;
    }
    
    return total_error / num_points;  // Return average squared error
}

int main() {
    // Example input
    int num_points = 4;
    int num_centers = 2;
    int dimensions = 2;
    
    // Data points: [x1, y1], [x2, y2], [x3, y3], [x4, y4]
    double data_points[4][2] = {{2.3, 4.5}, {1.2, 3.4}, {5.6, 7.8}, {6.7, 8.9}};
    
    // Centers: [cx1, cy1], [cx2, cy2]
    double centers[2][2] = {{2.0, 4.0}, {6.0, 8.0}};
    
    // Convert to pointers for easier handling
    double *data_ptr[4];
    double *centers_ptr[2];
    
    for (int i = 0; i < num_points; i++) {
        data_ptr[i] = data_points[i];
    }
    
    for (int i = 0; i < num_centers; i++) {
        centers_ptr[i] = centers[i];
    }
    
    // Compute squared error distortion
    double distortion = compute_squared_error_distortion(data_ptr, centers_ptr, 
                                                       num_points, num_centers, dimensions);
    
    printf("Squared Error Distortion: %.6f\n", distortion);
    
    return 0;
}
```

## Explanation

This solution implements the computation of squared error distortion as required by the Rosalind problem:

1. **euclidean_distance()**: Calculates the Euclidean distance between two points in n-dimensional space.

2. **find_nearest_center()**: For each data point, finds the nearest center among all given centers.

3. **compute_squared_error_distortion()**: Computes the total squared error by:
   - Finding the nearest center for each data point
   - Calculating the squared distance from each point to its nearest center
   - Returning the average of all squared distances

## Input Format
The program expects:
- Number of data points
- Number of centers  
- Dimensionality of points
- Data points as arrays of coordinates
- Centers as arrays of coordinates

## Output
The function returns the average squared error distortion, which represents how well the centers represent the data points on average.

## Time Complexity
O(n × k × d) where n is the number of data points, k is the number of centers, and d is the dimensionality.

## Space Complexity  
O(1) additional space (excluding input storage).