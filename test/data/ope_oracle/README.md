Test data for ope_oracle (test/ope_oracle.py): matrix.json has an objective of three components and one symmetric 2x2 matrix of
constants M, with the label "ope". bounds.json has the same objective, y1 - y2/2, and the constraints y1 + y2 <= 3, y1 <= 2 and
y2 >= -2, as polynomials in x >= 0.

With lambda^T M lambda >= 0 for lambda = (1, -1), i.e. 10.5 - 13.5 y1 - 2 y2 >= 0, the optimum is y = (29/27, -2), and the
objective 56/27. The matrix dual to M is P = 2/27 lambda lambda^T, since the coefficient of y1 is 1 in the objective and -13.5
here, and y1 <= 2 and y1 + y2 <= 3 aren't saturated.
