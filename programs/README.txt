Programs for "Charge against rotation: quasinormal modes at the Cauchy horizon of Kerr-Newman-de Sitter black holes".

Python 3.9 or newer. identities_exact.py and figure.py need nothing else; the other three need mpmath (tested with 1.4.1).
Each program prints its checks, contains wrong statements that it must reject (controls), and ends with one line
"RESULT ALL CHECKS PASSED". near_extremal.py needs about one minute, modes.py about 20 seconds, the others a few seconds. run_and_check.sh is used by the workflow.
The proofs in the paper do not depend on these programs.

identities_exact.py       The identities of Section 2, the angular identity (30) and the solvability condition at the photon orbit, as identities
                          between polynomials with rational coefficients; the expansion to first order in M in Section 5.2; the root 2.343838...
                          of 4x^3-48x+61. Four controls.
orbits_numeric.py         Independent numerical test of Theorem 1, 40 digits. It does not use the formulas of the proof: the orbit comes from the
                          angular velocity of null directions, lambda from a second derivative, the surface gravities from the norm of a Killing
                          field. 62 black holes. It also computes the critical value of Q^2/a^2 close to extremality at three distances and
                          extrapolates it. Controls: other values of the root, a changed constant in the limit formula, black holes with more charge.
figure.py [write]         Computes the curves of Figure 1 and the marks for the critical rotation. With "write" it writes ../paper/figure.tex, without it compares with this file. One control.
modes.py [m1,m2,...]      Quasinormal modes from power series and Newton's method: at the photon orbit (default m = 2,4) compared with Theorem 2, and
                          near -i sqrt(Lambda/3) for small black holes compared with Theorem 5; the coefficient of the non-smooth part at the Cauchy
                          horizon, and the two numbers of Theorem 3. Illustration only. Two controls.
near_extremal.py          Close to extremality. Exact: the identities of Sections 6 and 7, among them Lemma 12. Numerical: modes above the critical rotation
                          compared with formula (56); an estimate how close to extremality Theorem 6 begins to hold for all distances; the mode with
                          m = 0 of Theorem 7 for six black holes; below the critical rotation a count of zeros in boxes, tested first on a known
                          function. Six controls.
poly.py                   Exact polynomials, used by identities_exact.py and near_extremal.py.
