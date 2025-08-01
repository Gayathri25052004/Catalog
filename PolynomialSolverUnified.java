import java.math.BigInteger;
import java.util.Arrays;

public class PolynomialSolverUnified {

    // Decode a number given as string in base to double using BigInteger
    public static double decodeToDouble(String value, int base) {
        BigInteger bigInt = new BigInteger(value, base);
        // Convert to double (approximate if large)
        return bigInt.doubleValue();
    }

    /**
     * Gaussian elimination to solve Ax = b for x.
     * Matrix A is n x n, b is length n.
     * Returns solution vector x of length n.
     */
    public static double[] gaussianElimination(double[][] A, double[] b) {
        int n = b.length;
        double[][] mat = new double[n][n + 1];

        // Create augmented matrix [A|b]
        for (int i = 0; i < n; i++) {
            System.arraycopy(A[i], 0, mat[i], 0, n);
            mat[i][n] = b[i];
        }

        // Forward elimination
        for (int i = 0; i < n; i++) {
            // Partial pivoting
            int maxRow = i;
            for (int k = i + 1; k < n; k++) {
                if (Math.abs(mat[k][i]) > Math.abs(mat[maxRow][i])) {
                    maxRow = k;
                }
            }
            if (maxRow != i) {
                double[] temp = mat[i];
                mat[i] = mat[maxRow];
                mat[maxRow] = temp;
            }

            if (Math.abs(mat[i][i]) < 1e-14) {
                throw new ArithmeticException("Near-zero pivot encountered, numerical instability likely.");
            }

            // Eliminate rows below
            for (int k = i + 1; k < n; k++) {
                double factor = mat[k][i] / mat[i][i];
                for (int j = i; j <= n; j++) {
                    mat[k][j] -= factor * mat[i][j];
                }
            }
        }

        // Back substitution
        double[] x = new double[n];
        for (int i = n - 1; i >= 0; i--) {
            double sum = mat[i][n];
            for (int j = i + 1; j < n; j++) {
                sum -= mat[i][j] * x[j];
            }
            x[i] = sum / mat[i][i];
        }

        return x;
    }

    /**
     * Given arrays of keys, bases, and string values, 
     * and given minimum points k, solve for polynomial coefficients.
     */
    public static void solvePolynomial(String[] keys, String[] bases, String[] values, int k) {
        if (keys.length < k || bases.length < k || values.length < k) {
            System.err.println("Insufficient points for solving polynomial of required degree.");
            return;
        }

        int degree = k - 1;  // degree of polynomial = k-1

        // Parse x values from keys:
        int[] xs = new int[k];
        for (int i = 0; i < k; i++) {
            xs[i] = Integer.parseInt(keys[i]);
        }

        // Decode y values from bases and values inputs
        double[] ys = new double[k];
        for (int i = 0; i < k; i++) {
            int base = Integer.parseInt(bases[i]);
            ys[i] = decodeToDouble(values[i], base);
        }

        // Build Vandermonde matrix:
        // Each row: [x_i^degree, x_i^(degree-1), ..., x_i^1, 1]
        double[][] matrix = new double[k][k];
        for (int i = 0; i < k; i++) {
            for (int j = 0; j < k; j++) {
                matrix[i][j] = Math.pow(xs[i], degree - j);
            }
        }

        // Solve system
        double[] coeffs;
        try {
            coeffs = gaussianElimination(matrix, ys);
        } catch (ArithmeticException e) {
            System.err.println("Error solving system: " + e.getMessage());
            return;
        }

        // Print polynomial coefficients
        

        System.out.printf("Constant term (c) = %.12e%n", coeffs[coeffs.length - 1]);
    }

    public static void main(String[] args) {
        // === YOU CAN CHANGE INPUT HERE for testing ===

        // ----- SMALL EXAMPLE (degree 2 polynomial) -----
        /*
        String[] keysSmall = {"1", "2", "3"};
        String[] basesSmall = {"10", "2", "10"};
        String[] valuesSmall = {"4", "111", "12"};
        int kSmall = 3;
        System.out.println("Solving small input:");
        solvePolynomial(keysSmall, basesSmall, valuesSmall, kSmall);
        */

        // ----- LARGE EXAMPLE (degree 6 polynomial, k=7) -----
        String[] keysLarge = {"1", "2", "3", "4", "5", "6", "7", "8", "9", "10"};
        String[] basesLarge = {"6", "15", "15", "16", "8", "3", "3", "6", "12", "7"};
        String[] valuesLarge = {
            "13444211440455345511",
            "aed7015a346d63",
            "6aeeb69631c227c",
            "e1b5e05623d881f",
            "316034514573652620673",
            "2122212201122002221120200210011020220200",
            "20120221122211000100210021102001201112121",
            "20220554335330240002224253",
            "45153788322a1255483",
            "1101613130313526312514143"
        };
        int kLarge = 7;

        System.out.println("Solving large input:");
        solvePolynomial(keysLarge, basesLarge, valuesLarge, kLarge);
    }
}
