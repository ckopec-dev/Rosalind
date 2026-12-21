# Rosalind Problem: Implement the Lloyd Algorithm for k-Means Clustering

## Problem Description
The Lloyd algorithm is a classic iterative method for k-means clustering. Given a set of points and a number k, the algorithm partitions the points into k clusters by minimizing the sum of squared distances from each point to its cluster center.

## Solution in C

```c
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <float.h>

#define MAX_POINTS 1000
#define MAX_DIMENSIONS 100
#define MAX_ITERATIONS 1000

// Structure to represent a point
typedef struct {
    double coords[MAX_DIMENSIONS];
    int cluster;
} Point;

// Structure to represent a cluster center
typedef struct {
    double coords[MAX_DIMENSIONS];
} Center;

// Calculate Euclidean distance between two points
double euclidean_distance(Point *p1, Point *p2, int dimensions) {
    double sum = 0.0;
    for (int i = 0; i < dimensions; i++) {
        double diff = p1->coords[i] - p2->coords[i];
        sum += diff * diff;
    }
    return sqrt(sum);
}

// Calculate distance from point to center
double point_to_center_distance(Point *point, Center *center, int dimensions) {
    double sum = 0.0;
    for (int i = 0; i < dimensions; i++) {
        double diff = point->coords[i] - center->coords[i];
        sum += diff * diff;
    }
    return sqrt(sum);
}

// Initialize centers randomly
void initialize_centers(Point points[], int num_points, Center centers[], int k, int dimensions) {
    // Simple approach: use first k points as initial centers
    for (int i = 0; i < k; i++) {
        for (int j = 0; j < dimensions; j++) {
            centers[i].coords[j] = points[i].coords[j];
        }
    }
}

// Assign points to nearest cluster center
void assign_clusters(Point points[], int num_points, Center centers[], int k, int dimensions) {
    for (int i = 0; i < num_points; i++) {
        double min_distance = DBL_MAX;
        int nearest_center = 0;
        
        for (int j = 0; j < k; j++) {
            double distance = point_to_center_distance(&points[i], &centers[j], dimensions);
            if (distance < min_distance) {
                min_distance = distance;
                nearest_center = j;
            }
        }
        points[i].cluster = nearest_center;
    }
}

// Update cluster centers based on current assignments
void update_centers(Point points[], int num_points, Center centers[], int k, int dimensions) {
    // Initialize sums and counts for each center
    double sum[MAX_DIMENSIONS][MAX_POINTS];
    int count[MAX_POINTS] = {0};
    
    // Reset sums
    for (int i = 0; i < k; i++) {
        for (int j = 0; j < dimensions; j++) {
            sum[i][j] = 0.0;
        }
        count[i] = 0;
    }
    
    // Sum coordinates for each cluster
    for (int i = 0; i < num_points; i++) {
        int cluster_id = points[i].cluster;
        for (int j = 0; j < dimensions; j++) {
            sum[cluster_id][j] += points[i].coords[j];
        }
        count[cluster_id]++;
    }
    
    // Calculate new centers
    for (int i = 0; i < k; i++) {
        if (count[i] > 0) {
            for (int j = 0; j < dimensions; j++) {
                centers[i].coords[j] = sum[i][j] / count[i];
            }
        }
    }
}

// Lloyd algorithm implementation
void lloyd_algorithm(Point points[], int num_points, Center centers[], int k, int dimensions) {
    for (int iter = 0; iter < MAX_ITERATIONS; iter++) {
        // Assign points to clusters
        assign_clusters(points, num_points, centers, k, dimensions);
        
        // Save old centers for convergence check
        Center old_centers[MAX_POINTS];
        for (int i = 0; i < k; i++) {
            for (int j = 0; j < dimensions; j++) {
                old_centers[i].coords[j] = centers[i].coords[j];
            }
        }
        
        // Update centers
        update_centers(points, num_points, centers, k, dimensions);
        
        // Check for convergence (optional - can be simplified)
        int converged = 1;
        for (int i = 0; i < k; i++) {
            double distance = euclidean_distance(
                &(Point){.coords = {old_centers[i].coords[0], old_centers[i].coords[1]}},
                &(Point){.coords = {centers[i].coords[0], centers[i].coords[1]}}, 
                dimensions
            );
            if (distance > 1e-6) {
                converged = 0;
                break;
            }
        }
        
        if (converged) break;
    }
}

// Print results
void print_results(Point points[], int num_points, Center centers[], int k, int dimensions) {
    // Print cluster assignments for each point
    printf("Cluster assignments:\n");
    for (int i = 0; i < num_points; i++) {
        printf("%d ", points[i].cluster);
    }
    printf("\n");
    
    // Print final centers
    printf("Final cluster centers:\n");
    for (int i = 0; i < k; i++) {
        printf("Center %d: ", i);
        for (int j = 0; j < dimensions; j++) {
            printf("%.3f ", centers[i].coords[j]);
        }
        printf("\n");
    }
}

int main() {
    // Example input
    int num_points = 6;
    int k = 2;
    int dimensions = 2;
    
    Point points[MAX_POINTS] = {
        {{0.3, 1.0}, -1},
        {{1.0, 0.3}, -1},
        {{0.7, 0.8}, -1},
        {{0.5, 0.6}, -1},
        {{0.8, 0.9}, -1},
        {{0.2, 0.4}, -1}
    };
    
    Center centers[MAX_POINTS];
    
    // Initialize centers
    initialize_centers(points, num_points, centers, k, dimensions);
    
    // Run Lloyd algorithm
    lloyd_algorithm(points, num_points, centers, k, dimensions);
    
    // Print results
    print_results(points, num_points, centers, k, dimensions);
    
    return 0;
}
```

## Explanation

This C implementation of the Lloyd algorithm for k-means clustering includes:

1. **Point and Center Structures**: 
   - `Point` structure stores coordinates and cluster assignment
   - `Center` structure stores cluster center coordinates

2. **Key Functions**:
   - `euclidean_distance()`: Calculates distance between two points
   - `assign_clusters()`: Assigns each point to the nearest cluster center
   - `update_centers()`: Recalculates cluster centers based on current assignments
   - `lloyd_algorithm()`: Implements the complete Lloyd iteration process

3. **Algorithm Steps**:
   - Initialize k cluster centers
   - Assign each point to its nearest center
   - Update centers based on current assignments
   - Repeat until convergence or maximum iterations reached

4. **Convergence Check**: 
   - Compares old and new centers to determine if algorithm has converged
   - Uses a small threshold (1e-6) for floating-point comparison

The implementation handles the core k-means clustering problem with proper iterative updates, making it suitable for Rosalind's requirements.