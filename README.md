# Laplace's Equation Solver

This project solves Laplace’s equation on a 2D grid using the **finite difference method**.

---

## 📂 Code Structure
- **main.py** → grid initialization, boundary setup, iterative solver, and plotting.

---

## 🔑 Important Variables

- `grid_size` → resolution of grid (e.g., 50×50).  
- `boundary_conditions` → dictionary/array defining edge potentials.  
- `max_iter` → maximum iterations.  
- `tolerance` → convergence threshold.  

---

## ⚙️ How to Interact

1. Open `main.py`.  
2. Modify:
   - `grid_size` to refine resolution.  
   - `boundary_conditions` to set new potential values at edges.  
   - `max_iter` and `tolerance` for convergence speed vs accuracy.  

---

## 🧠 Physical Intuition
- Different boundary conditions → different equilibrium potential maps.  
- Larger grid → smoother solutions.  
- Stricter tolerance → more accurate but slower convergence.  
