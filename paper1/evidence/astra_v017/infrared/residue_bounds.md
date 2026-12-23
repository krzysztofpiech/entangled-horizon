# Independent interval verification of Table II

Run `python root_interval.py` first and then `python residue_interval.py` in normal Python with assertions enabled and python-flint 0.9.0. The first file has its own integration proof in the docstring. The second uses its four sign brackets and the article's analytic count. Each bracket then contains exactly one root. The following hand estimates control truncation and quadrature for the second file. Arb and Acb enclose all node, weight and arithmetic errors at 180 bits. This is a new interval check with explicit analytic error budgets, independent of the archive's spectral grid. It is not a machine-checked proof of the error estimates.

## Regularized integrals

Let c, d, epsilon, B_j be as in Sec. V at a root. With k(t) = 1/(2 sinh(pi t)), integrate from zero to infinity

    Q = integral k(t) [conj(F_A F_B) - d] dt,
    R_j = integral b(t) [|F_j|^2 - c] dt.

Both integrands are regular at zero. Since b-k = -1/(1+exp(pi t)), its integral is -log(2)/pi. At the true root, Re d=0 and epsilon Im d=c, giving

    X = Re c_1 = Re Q,
    B_j = m_j + R_j - epsilon Im Q - c log(2)/pi,

where m_j is the full unweighted mass, computed from Appendix B. These identities are applied at the enclosed root. They need not hold at other points inside the input interval. In the basis (v, Zv) the matrix N has rows (2X, B_B) and (B_A, 0). Its squared singular values have sum 4X^2+B_A^2+B_B^2 and product (B_A B_B)^2. Finally, G' = 2 Re(F_u(0) partial_u F_u(0)).

## Gauss error

On a panel of length L, for a function holomorphic on and inside the Bernstein ellipse of parameter 3 and bounded there by M, the 56-point Gauss-Legendre error is at most 2 L M 3^(-111). Indeed, degree 111 is exact. The omitted Chebyshev coefficients are bounded by 2 M 3^(-j), giving uniform tail M 3^(-111). The integral and the positive rule each have norm L. In a double integral the telescoping error is bounded by 4 L_total^2 M 3^(-111), provided each variable satisfies the same estimate with the other real.

## Momentum integrals

Write x=exp(v) and H0=H/K_H. Integrate in v from log(1/2) to log(26), in eight equal panels of length less than 1/2. Each ellipse has |Im v|<1/3 and real extension less than 1/6 beyond its panel, so |x|<31, |Im x|<31/3, and |H0|<37 exp(27). The Gaussian is analytically continued from the interior of the cutoff interval. For real |t|<=24 and 0<=u<=1, the phase factor has modulus <=exp(31/3+8). A u derivative costs at most 31. The double integral uses H0(v) H0(w) sin(u(x-y))/(v-w), where w is real and y=exp(w). By the entire sinc factor and the integral average of the exponential along the segment from w to v, the quotient is bounded by 31 exp(31/3). The diagonal value is u x. Thus M=10^28 covers the transform, derivative, H0 squared, and mass integrands. Since the total length is less than 4, every such quadrature error is below 10^(-23).

On the omitted real ray x>=26 put z=x-6. Then H0 dv=f(x) dx with f=(1+6/x) exp(-z^2/4). The integrals there of f, x f, and x f^2 are bounded by 1.24(2/20) exp(-100), (2+12/10) exp(-100), and 2 exp(-200), respectively, by the Gaussian tail inequality and (x+6)^2/x <= z+20. The full integrals of f and x f are each below 50 by full-line Gaussian bounds. On the real double integral the quotient is bounded by x+y. Thus even both omitted strips contribute less than 10^(-38). The script adds 10^(-22) per real component before normalization to cover all these errors.

## Frequency integrals

Use panels with endpoints 0, 1/2, 1, 2, 4, 8, 16, 24. The ellipses have |Im t|<6. To extend products, replace every conjugated entire factor F(t) by its Schwarz reflection conj(F(conj(t))). Each transform and its t derivative have modulus below 10^9. Indeed on the finite momentum range use integral H < 0.376 from root_interval.py, |v|<3.3 and exp(6|v|)<=26^6. On the real momentum tail use K_H<1, (x-6)^2/4 >= 100+10(x-26), and x^6 max(1,log x) <= 26^7 exp(7(x-26)/26). Thus either product has derivative bounded by 2 times 10^18.

The first ellipse satisfies Re t >= -1/6, |Im t|<=1/3. Here |sinh(pi t)|^2 = sinh^2(pi Re t)+sin^2(pi Im t) >= 4 |t|^2. Consequently |t k(t)|<=1/4 and |t b(t)|<=exp(pi/6)/4. Differences in the regularized integrands vanish at zero and the preceding derivative bound controls the quotient by t. All subsequent ellipses have Re t >= 1/3, and both kernels have modulus less than one there. Therefore M=10^20 covers the regularized integrands. The total frequency quadrature error is below 10^(-30). For real t>=24 the difference factors have modulus below 2 and b(t)<=k(t)<=2 exp(-pi t), so the remaining integral is below 4 exp(-24 pi)/pi < 10^(-32). The script adds 10^(-29) per real component in addition to the errors propagated at the nodes.
