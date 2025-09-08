# Laplace's Equation Solver

Finite-difference solver for 2D potential fields.

---

## 📂 Code Structure
- **main.py** → grid setup + iteration loop

---

## 🔑 Important Variables
- `grid_size`: resolution
- `boundary_conditions`: edge potentials
- `max_iter`, `tolerance`

---

## ⚙️ How to Interact
Edit boundary conditions to change the equilibrium potential distribution.

---

## 🧠 Physical Intuition
- Changing edges reshapes field lines
- More iterations → better convergence

---

## 🧮 Numerical Models
- **Jacobi iteration method**
- Optionally **Gauss–Seidel** update rule for faster convergence
- Based on **finite difference discretization** of Laplace’s equation
