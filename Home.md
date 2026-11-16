# NUMERICAL SOLUTIONS



## Finite-difference discretization of the integro-differential equation



To independently verify the analytical solution derived in the previous section, the governing Fredholm integro-differential equation is discretized using a finite-difference approach. The numerical formulation is developed directly from the original governing equation given in Eq. (\ref{eq:25}) subjected to the homogeneous Dirichlet boundary conditions $F(-1)=F(1)=0,$. The computational domain $[-1,1]$ is divided into $N+1$ equally spaced subintervals, defining the nodal coordinates



$$

Y_i=-1+ih,\qquad h=\frac{2}{N+1},

\label{eq:fd_grid}

$$



for $i=0,1,\ldots,N+1$. Here, $N$ denotes the number of interior nodes, while $Y_0=-1$ and $Y_{N+1}=1$ correspond to the boundaries. The numerical approximation to $F(Y_i)$ is denoted by $F_i$. At each interior node, the second derivative is approximated using the standard second-order central-difference formula,



$$

F''(Y_i)=

\frac{F(Y_{i-1})-2F(Y_i)+F(Y_{i+1})}{h^2}

+O(h^2).

$$



The integral given in Eq. (\ref{eq:27}) is approximated using the composite trapezoidal rule,



$$

I_h=\frac{h}{2}\left[F_0\Psi_0+2\sum_{j=1}^{N}F_j\Psi_j+F_{N+1}\Psi_{N+1}\right].

$$



Since the boundary conditions impose $F_0=F_{N+1}=0$, this expression simplifies to



$$

I_h=h\sum_{j=1}^{N}F_j\Psi_j.

\label{eq:40}

$$



Substituting these approximations into the governing equation given in Eq. (\ref{eq:25}) yields



$$

\frac{F_{i-1}-2F_i+F_{i+1}}{h^2}

-\Lambda\delta^2h\Psi_i\sum_{j=1}^{N}F_j\Psi_j

=\Pi_D.

\label{eq:41}

$$



Although the original equation contains the nonlocal integral term given in Eq. (\ref{eq:27}), the latter discrete formulation remains linear. Its feature is that the approximation at each interior node depends on all interior nodal values through the quadrature approximation of the integral. Introducing the vectors



$$

\mathbf f=\begin{pmatrix}F_1\\F_2\\\vdots\\F_N\end{pmatrix},\qquad

\boldsymbol\psi=\begin{pmatrix}\Psi_1\\\Psi_2\\\vdots\\\Psi_N\end{pmatrix},\qquad

\mathbf 1=\begin{pmatrix}1\\1\\\vdots\\1\end{pmatrix},

$$



the discrete equations given in Eq. (\ref{eq:41}) can be expressed in matrix form as



$$

\left(\mathbf D-\Lambda\delta^2h\,\boldsymbol\psi\boldsymbol\psi^T\right)\mathbf f=\Pi_D\mathbf 1,

\label{eq:42}

$$



where



$$

\mathbf D=\frac{1}{h^2}\begin{pmatrix}

-2&1&0&\cdots&0\\

1&-2&1&\ddots&\vdots\\

0&1&-2&\ddots&0\\

\vdots&\ddots&\ddots&\ddots&1\\

0&\cdots&0&1&-2

\end{pmatrix}

\label{eq:43}

$$



is the tridiagonal matrix associated with the second-order central-difference approximation. Defining



$$

\mathbf A=\mathbf D-\Lambda\delta^2h\,\boldsymbol\psi\boldsymbol\psi^T,

\qquad \mathbf b=\Pi_D\mathbf 1,

\label{eq:44}

$$



the numerical problem reduces to the linear algebraic system



$$

\mathbf A\mathbf f=\mathbf b.

\label{eq:45}

$$



An important property of this formulation is that the nonlocal contribution constitutes a rank-one modification of the tridiagonal finite-difference matrix. Furthermore, for $\Lambda\geq0$, the coefficient matrix is symmetric and negative definite. Indeed, for any nonzero vector $\mathbf x\in\mathbb R^N$,



$$

\mathbf x^T\mathbf A\mathbf x

=\mathbf x^T\mathbf D\mathbf x

-\Lambda\delta^2h\left(\boldsymbol\psi^T\mathbf x\right)^2<0,

$$



because $\mathbf D$ is negative definite under homogeneous Dirichlet boundary conditions. Therefore, the discrete system admits a unique solution for every $N\geq1$ and $\Lambda\geq0$.



This matrix formulation provides a basis for the numerical strategies considered below. The first approach employs a conventional dense linear-system solver, whereas the subsequent formulations exploit the special structure of the discrete operator to reduce computational cost.



## Direct solution by Gaussian elimination



As a base numerical strategy, the linear system obtained from the finite-difference discretization in the previous subsection, is solved by Gaussian elimination with partial pivoting. In this approach, the coefficient matrix $\mathbf A\in\mathbb R^{N\times N}$, given in Eq. (\ref{eq:45}), is assembled explicitly and treated as a general dense matrix. No use is made of its tridiagonal-plus-rank-one structure. This baseline implementation serves as a point of comparison against the computational advantages of the subsequent formulations can be assessed.



For completeness, the entries of the coefficient matrix and the right-hand side of Eq. (\ref{eq:45}) are:



$$

A_{ij}=\frac{-2\delta_{ij}+\delta_{i,j-1}+\delta_{i,j+1}}{h^2}-\Lambda\delta^2h\Psi_i\Psi_j,

\label{eq:46}

$$



and $b_i=\Pi_D$, with $i,j=1,\ldots,N$, where $\delta_{ij}$ denotes the Kronecker delta. The boundary values are already incorporated through the homogeneous Dirichlet conditions.



As we know, Gaussian elimination transforms the system $\mathbf A\mathbf f=\mathbf b$ into an equivalent upper-triangular system. To improve numerical robustness, partial pivoting is performed at each elimination step. At step $k$, a pivot row $p$ is selected according to



$$

p=\operatorname*{arg\,max}_{k\leq i\leq N}\left|A_{ik}^{(k)}\right|,

\label{eq:47}

$$



where $A^{(k)}$ denotes the coefficient matrix at the beginning of elimination step $k$. The resulting nodal solution $\mathbf f$ is used to evaluate the discrete integral $I_h$, the derived quantities, and the discrepancies with respect to the analytical solution. Because all subsequent algebraic strategies will be applied to the same finite-difference discretization, their numerical solutions are expected to agree up to floating-point effects. Accordingly, comparisons of accuracy against the analytical reference assess the discretization, whereas comparisons of execution time and memory requirements assess the efficiency of the respective linear-system solvers.

The complete computational procedure, including matrix assembly, partial pivoting, forward elimination, and backward substitution, is summarized in Algorithm 1.



> **Algorithm 1: Dense Gaussian elimination with partial pivoting for the finite-difference system**

> 

> **Require:** Number of interior nodes $N$; parameters $\Pi_D,\Lambda,\delta$; pivot threshold $\tau\geq 0$.

> **Ensure:** Nodal solution $\mathbf f=(F_1,\ldots,F_N)^T$ or a failure message.

> 

> 1. $h \gets 2/(N+1)$

> 2. **for** $i=1,\ldots,N$ **do**

>    - $Y_i \gets -1+ih$; $\Psi_i \gets \cosh(\delta Y_i)/\cosh(\delta)$

>    - $b_i \gets \Pi_D$

>    - **for** $j=1,\ldots,N$ **do**

>      - $A_{ij} \gets \frac{-2\delta_{ij}+\delta_{i,j-1}+\delta_{i,j+1}}{h^2}-\Lambda\delta^2h\Psi_i\Psi_j$

> 3. **for** $k=1,\ldots,N-1$ **do**

>    - $p \gets \operatorname*{arg\,max}_{k\leq i\leq N}|A_{ik}|$

>    - **if** $|A_{pk}|\leq\tau$ **then return** `Failure`

>    - **if** $p\neq k$ **then** Swap rows $p$ and $k$ of $\mathbf A$; swap $b_p$ and $b_k$

>    - **for** $i=k+1,\ldots,N$ **do**

>      - $m_{ik} \gets A_{ik}/A_{kk}$

>      - $A_{ik} \gets 0$

>      - **for** $j=k+1,\ldots,N$ **do**

>        - $A_{ij} \gets A_{ij}-m_{ik}A_{kj}$

>      - $b_i \gets b_i-m_{ik}b_k$

> 4. **if** $|A_{NN}|\leq\tau$ **then return** `Failure`

> 5. $F_N \gets b_N/A_{NN}$

> 6. **for** $i=N-1,N-2,\ldots,1$ **do**

>    - $F_i \gets \frac{b_i-\sum_{j=i+1}^{N}A_{ij}F_j}{A_{ii}}$

> 7. **return** $\mathbf f$



## Augmented-system formulation



An alternative representation of the discrete problem can be obtained by treating the nonlocal integral as an additional unknown. Expression Eq. (\ref{eq:40}) as



$$

I_h=h\sum_{j=1}^{N}F_j\Psi_j=h\boldsymbol\psi^T\mathbf f.

\label{eq:48}

$$



and introducing the notation $\gamma=\Lambda\delta^2$, the finite-difference equations given in Eq. (\ref{eq:41}) become



$$

\mathbf D\mathbf f-\gamma\boldsymbol\psi I_h=\Pi_D\mathbf 1,

\label{eq:49}

$$



while the quadrature relation in Eq. (\ref{eq:48}) supplies the additional equation



$$

-h\boldsymbol\psi^T\mathbf f+I_h=0.

\label{eq:50}

$$



Combining Eqs. (\ref{eq:49}) and (\ref{eq:50}) yields the $(N+1)\times(N+1)$ augmented linear system



$$

\begin{pmatrix}

\mathbf D & -\gamma\boldsymbol\psi\\

-h\boldsymbol\psi^T & 1

\end{pmatrix}

\begin{pmatrix}

\mathbf f\\ I_h

\end{pmatrix}

=

\begin{pmatrix}

\Pi_D\mathbf 1\\ 0

\end{pmatrix}.

\label{eq:aug_block_system}

$$



To make its structure explicit, the augmented coefficient matrix can also be displayed as



$$

\mathbf A_{\mathrm{aug}}=

\left(

\begin{array}{ccccc|c}

-2/h^2 & 1/h^2 & 0 & \cdots & 0 & -\gamma\Psi_1\\

1/h^2 & -2/h^2 & 1/h^2 & \ddots & \vdots & -\gamma\Psi_2\\

0 & 1/h^2 & -2/h^2 & \ddots & 0 & -\gamma\Psi_3\\

\vdots & \ddots & \ddots & \ddots & 1/h^2 & \vdots\\

0 & \cdots & 0 & 1/h^2 & -2/h^2 & -\gamma\Psi_N\\ \hline

-h\Psi_1 & -h\Psi_2 & -h\Psi_3 & \cdots & -h\Psi_N & 1

\end{array}

\right).

$$



Unlike the dense $N\times N$ matrix of the direct formulation developed in the previous subsection, $\mathbf A_{\mathrm{aug}}$ contains a tridiagonal principal block coupled to one additional row and column. Consequently, the augmented matrix has $O(N)$ nonzero entries, although its final row and column are generally dense.



For the baseline approach, treating the original matrix as a general dense matrix and applying Gaussian elimination requires $O(N^3)$ arithmetic operations (Burden and Faires, 2005, p. 367) and $O(N^2)$ storage. Simply enlarging the system does not, by itself, reduce this cost: a generic dense solver applied to Eq. (\ref{eq:aug_block_system}) also has cubic computational complexity. The advantage of the augmented formulation arises only when its block structure is exploited.



## Schur-complement reduction



The Schur complement can be understood as an extension of Gaussian elimination to linear systems whose coefficient matrices are partitioned into blocks (Zhang, 2005). Rather than eliminating individual unknowns one at a time, block elimination removes an entire group of variables, at the same time that it preserves its influence on the remaining equations. To illustrate the procedure, consider the nonhomogeneous block system



$$

\begin{pmatrix}

\mathbf P & \mathbf Q\\

\mathbf R & \mathbf T\end{pmatrix}

\begin{pmatrix}

\mathbf x\\

\mathbf y\end{pmatrix}

=\begin{pmatrix}

\mathbf c\\

\mathbf d

\end{pmatrix},

$$



where the blocks have compatible dimensions and $\mathbf P$ is nonsingular. This system represents two coupled equations, $\mathbf P\mathbf x+\mathbf Q\mathbf y=\mathbf c$ and $\mathbf R\mathbf x+\mathbf T\mathbf y=\mathbf d$. Following the standard method of elimination, we can multiply the first equation by $-\mathbf R\mathbf P^{-1}$ and adding the result to the second, eliminating $\mathbf x$ and yielding



$$

\left(\mathbf T-\mathbf R\mathbf P^{-1}\mathbf Q\right)\mathbf y

=\mathbf d-\mathbf R\mathbf P^{-1}\mathbf c.

$$



Precisely the matrix



$$

\mathbf S=\mathbf T-\mathbf R\mathbf P^{-1}\mathbf Q

\label{eq:55}

$$



is called the *Schur complement* of $\mathbf P$ in the original coefficient matrix (Zhang, 2005, p. 18). Thus, block elimination replaces the coupled system by a smaller one for $\mathbf y$; once this variable is known, $\mathbf x$ is recovered from $\mathbf P\mathbf x=\mathbf c-\mathbf Q\mathbf y$. The reduction is exact and does not introduce an additional discretization or approximation error. For our present electrokinetic model, we can compare the augmented system derived in Eq. (\ref{eq:aug_block_system}) with Eq. (\ref{eq:55}), identifying $\mathbf P=\mathbf D$, $\mathbf Q=-\gamma\boldsymbol\psi$, $\mathbf R=-h\boldsymbol\psi^T$, and $\mathbf T=1$. The homogeneous Dirichlet boundary conditions make $\mathbf D$ symmetric negative definite and therefore nonsingular, so the block elimination is well defined.



In this case, the Schur complement is a scalar rather than a matrix:



$$

S=1-\gamma h\boldsymbol\psi^T\mathbf D^{-1}\boldsymbol\psi.

$$



Eliminating the nodal vector $\mathbf f$ accordingly leaves the single equation



$$

S I_h=h\Pi_D\boldsymbol\psi^T\mathbf D^{-1}\mathbf 1.

\label{eq:schur_integral_equation}

$$



To avoid forming $\mathbf D^{-1}$, define two auxiliary vectors by solving



$$

\mathbf D\mathbf z=\Pi_D\mathbf 1,

\qquad

\mathbf D\mathbf v=\gamma\boldsymbol\psi.

\label{eq:schur_two_solves}

$$



The two tridiagonal systems arising from the Schur-complement reduction can be solved efficiently using the Thomas algorithm, a specialized form of Gaussian elimination for tridiagonal matrices [ThomasReference]. This procedure consists of a forward elimination followed by backward substitution, requiring $O(N)$ arithmetic operations and $O(N)$ storage. Since both systems share the same coefficient matrix $\mathbf D$, its tridiagonal factorization can be computed once and reused for both right-hand sides. Consequently, the complete Schur-complement formulation can be implemented with linear computational and storage complexity, without explicitly forming $\mathbf D^{-1}$.



The discrete integral and the nodal solution are then obtained as



$$

I_h=\frac{h\boldsymbol\psi^T\mathbf z}

{1-h\boldsymbol\psi^T\mathbf v}, \qquad \mathbf f=\mathbf z+I_h\mathbf v.

$$



These expressions recover the solution of the same finite-difference system considered in the direct Gaussian-elimination approach; only the algebraic solution strategy changes. The resulting computational procedure is summarized in Algorithm 2.



Finally, it is worth observing that the scalar denominator cannot vanish for $\Lambda\geq0$. Indeed, $\mathbf D^{-1}$ is negative definite and $\gamma\geq0$, implying



$$

S=1-\gamma h\boldsymbol\psi^T\mathbf D^{-1}\boldsymbol\psi

\geq1>0.

\label{eq:schur_positivity}

$$



Hence the reduced scalar equation and the augmented system admit unique solutions in this parameter range.



As will be shown in the Section 8, the computational benefit arises from exploiting the tridiagonal structure of $\mathbf D$. Whereas dense Gaussian elimination requires $O(N^3)$ arithmetic operations and $O(N^2)$ storage, a tridiagonal factorization and solve require $O(N)$ operations and storage. The two auxiliary systems share the same coefficient matrix, allowing its factorization to be reused; the remaining vector products also require $O(N)$ work. Therefore, the complete Schur-complement implementation has linear arithmetic and storage complexity when a suitable tridiagonal solver is used.



> **Algorithm 2: Schur-complement reduction for the finite-difference system**

> 

> **Require:** Number of interior nodes $N$; parameters $\Pi_D,\Lambda,\delta$.

> **Ensure:** Nodal solution $\mathbf f=(F_1,\ldots,F_N)^T$ and discrete integral $I_h$.

> 

> 1. $h \gets 2/(N+1)$; $\gamma \gets \Lambda\delta^2$

> 2. **for** $i=1,\ldots,N$ **do**

>    - $Y_i \gets -1+ih$

>    - $\Psi_i \gets \cosh(\delta Y_i)/\cosh(\delta)$

>    - $a_i \gets h^{-2}$; $d_i \gets -2h^{-2}$; $c_i \gets h^{-2}$

>    - $r_i^{(1)} \gets \Pi_D$; $r_i^{(2)} \gets \gamma\Psi_i$

> 3. $a_1 \gets 0$; $c_N \gets 0$

> 

> **Tridiagonal factorization (Thomas algorithm)**

> 4. **for** $i=2,\ldots,N$ **do**

>    - $m_i \gets a_i/d_{i-1}$

>    - $d_i \gets d_i-m_ic_{i-1}$

>    - $r_i^{(1)} \gets r_i^{(1)}-m_ir_{i-1}^{(1)}$

>    - $r_i^{(2)} \gets r_i^{(2)}-m_ir_{i-1}^{(2)}$

> 

> **Backward substitution**

> 5. $z_N \gets r_N^{(1)}/d_N$

> 6. $v_N \gets r_N^{(2)}/d_N$

> 7. **for** $i=N-1,N-2,\ldots,1$ **do**

>    - $z_i \gets \frac{r_i^{(1)}-c_iz_{i+1}}{d_i}$

>    - $v_i \gets \frac{r_i^{(2)}-c_iv_{i+1}}{d_i}$

> 

> **Schur-complement evaluation**

> 8. $S \gets 1-h\sum_{i=1}^{N}\Psi_iv_i$

> 9. $I_h \gets \frac{h\sum_{i=1}^{N}\Psi_iz_i}{S}$

> 

> **Solution reconstruction**

> 10. **for** $i=1,\ldots,N$ **do**

>     - $F_i \gets z_i+I_hv_i$

> 11. **return** $\mathbf f,I_h$