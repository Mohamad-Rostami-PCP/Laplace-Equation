import numpy as np
import matplotlib.pyplot as plt
import time

# ==============================
# Adjustable Parameters
# ==============================
dx = 0.1  # grid spacing along x
dy = 0.1  # grid spacing along y
x_max = 2.0
y_max = 2.0
grid_size_x = int(x_max / dx) + 1
grid_size_y = int(y_max / dy) + 1

max_iterations = 10000
tolerance = 1e-5


# ==============================
# Utility Functions
# ==============================
def estimate_runtime(grid_size_x, grid_size_y, max_iterations):
    """
    Estimate runtime for Gauss-Seidel based on grid size and iterations.
    Very rough heuristic assuming ~1 microsecond per point update.
    """
    total_points = grid_size_x * grid_size_y
    est_time_sec = total_points * max_iterations * 1e-6  # 1 microsecond per update
    if est_time_sec < 1:
        print(f"Estimated runtime: {est_time_sec * 1000:.1f} ms")
    elif est_time_sec < 60:
        print(f"Estimated runtime: {est_time_sec:.2f} seconds")
    else:
        print(f"Estimated runtime: {est_time_sec / 60:.2f} minutes")


def normalize_vectors_relative_to_max_safe(Ex, Ey):
    """
    Normalize electric field vectors (Ex, Ey) relative to the largest vector magnitude.
    Safeguards against division by zero or infinite values.
    """
    magnitude = np.sqrt(Ex**2 + Ey**2)
    max_magnitude = np.nanmax(magnitude)
    if max_magnitude <= 0 or np.isinf(max_magnitude):
        return np.zeros_like(Ex), np.zeros_like(Ey)
    return Ex / max_magnitude, Ey / max_magnitude


def blank_top_right_square(V, Ex, Ey, dx, dy):
    """
    Blank out the top-right square region where x ∈ [1,2] and y ∈ [1,2].
    """
    x = np.linspace(0, x_max, grid_size_x)
    y = np.linspace(0, y_max, grid_size_y)
    X, Y = np.meshgrid(x, y, indexing='ij')

    mask = (X >= 1) & (Y >= 1)
    V[mask] = np.nan
    Ex[mask] = np.nan
    Ey[mask] = np.nan
    return V, Ex, Ey


# ==============================
# Step 0: Initialize Grid & Boundary Conditions
# ==============================
V = np.zeros((grid_size_x, grid_size_y))  # Potential grid

# Boundary conditions
V[0, :] = 0  # x=0, y=[0,2]
V[:, 0] = 0  # y=0, x=[0,2]
V[int(1/dx):, int(1/dy)] = 1  # x=[1,2], y=1
V[int(1/dx), int(1/dy):] = 1  # x=1, y=[1,2]

# Linear variation boundaries
for i in range(int(1/dx) + 1):
    V[i, -1] = i / (1/dx)  # x=[0,1], y=2
for j in range(int(1/dy) + 1):
    V[-1, j] = j / (1/dy)  # x=2, y=[0,1]

# Estimate runtime before computation
estimate_runtime(grid_size_x, grid_size_y, max_iterations)


# ==============================
# Step 1: Solve using Gauss-Seidel
# ==============================
start_time = time.time()
for iteration in range(max_iterations):
    V_old = V.copy()

    for i in range(1, grid_size_x - 1):
        for j in range(1, grid_size_y - 1):
            # Skip boundary points (only solve inside box)
            if not (
                i == 0 or j == 0 or i == grid_size_x - 1 or j == grid_size_y - 1 or
                (i >= int(1/dx) and j == int(1/dy)) or
                (i == int(1/dx) and j >= int(1/dy))
            ):
                V[i, j] = 0.25 * (V[i+1, j] + V[i-1, j] + V[i, j+1] + V[i, j-1])

    if np.max(np.abs(V - V_old)) < tolerance:
        print(f"Converged after {iteration + 1} iterations.")
        break
else:
    print("Did not converge within the maximum number of iterations.")
print(f"Solve time: {time.time() - start_time:.2f} seconds")


# ==============================
# Step 2: Calculate Electric Field
# ==============================
Ex = np.zeros_like(V)
Ey = np.zeros_like(V)

for i in range(1, grid_size_x - 1):
    for j in range(1, grid_size_y - 1):
        Ex[i, j] = -(V[i+1, j] - V[i-1, j]) / (2 * dx)
        Ey[i, j] = -(V[i, j+1] - V[i, j-1]) / (2 * dy)

# Normalize E relative to largest vector
Ex, Ey = normalize_vectors_relative_to_max_safe(Ex, Ey)

# Blank out top-right square
V, Ex, Ey = blank_top_right_square(V, Ex, Ey, dx, dy)

# ==============================
# Step 3: Plot Results
# ==============================
x = np.linspace(0, x_max, grid_size_x)
y = np.linspace(0, y_max, grid_size_y)
X, Y = np.meshgrid(x, y, indexing='ij')

# Plot Potential
plt.figure(figsize=(10, 8))
plt.contourf(X, Y, V, levels=50, cmap="jet")
plt.colorbar(label="Potential V")
plt.title("Potential Distribution")
plt.xlabel("x")
plt.ylabel("y")
plt.axis("equal")
plt.show()

# Plot Electric Field
plt.figure(figsize=(10, 8))
plt.quiver(X, Y, Ex, Ey, color="black", scale=20)
plt.title("Normalized Electric Field Vectors")
plt.xlabel("x")
plt.ylabel("y")
plt.axis("equal")
plt.show()
