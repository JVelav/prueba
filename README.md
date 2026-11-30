package com.mycompany.congruencialvarianzarecursivo;

import java.util.Scanner;
import java.util.function.Predicate;

public class CongruencialVarianzaRecursivo {

    static final Scanner sc = new Scanner(System.in);

    // ================= ENTRADA DE DATOS (recursiva) =================
    static long leerLong(String msg, Predicate<Long> valido, String error) {
        System.out.print(msg);
        try {
            long v = Long.parseLong(sc.nextLine().trim());
            if (valido.test(v)) return v;
        } catch (NumberFormatException e) { }
        System.out.println("  -> " + error);
        return leerLong(msg, valido, error);
    }

    static double leerDouble(String msg, Predicate<Double> valido, String error) {
        System.out.print(msg);
        try {
            double v = Double.parseDouble(sc.nextLine().trim());
            if (valido.test(v)) return v;
        } catch (NumberFormatException e) { }
        System.out.println("  -> " + error);
        return leerDouble(msg, valido, error);
    }

    // ================= CONGRUENCIAL MULTIPLICATIVO =================
    static void generar(double[] r, int i, long x, long a, long m) {
        if (i == r.length) return;
        long siguiente = (a * x) % m;
        r[i] = (double) siguiente / (m - 1);
        generar(r, i + 1, siguiente, a, m);
    }

    // ================= PRUEBA DE VARIANZA =================
    static double suma(double[] r, int i) {
        return (i == r.length) ? 0 : r[i] + suma(r, i + 1);
    }

    static double sumaCuadrados(double[] r, int i, double media) {
        if (i == r.length) return 0;
        double d = r[i] - media;
        return d * d + sumaCuadrados(r, i + 1, media);
    }

    static double varianza(double[] r) {
        double media = suma(r, 0) / r.length;
        return sumaCuadrados(r, 0, media) / (r.length - 1);
    }

    // ================= CHI-CUADRADA INVERSA (recursiva) =================
    static final double[] LANCZOS = {76.18009172947146, -86.50532032941677,
            24.01409824083091, -1.231739572450155,
            0.1208650973866179e-2, -0.5395239384953e-5};

    static double lanczosSerie(int j, double y, double ser) {
        if (j == LANCZOS.length) return ser;
        return lanczosSerie(j + 1, y + 1, ser + LANCZOS[j] / (y + 1));
    }

    static double lnGamma(double x) {
        double tmp = x + 5.5;
        tmp -= (x + 0.5) * Math.log(tmp);
        double ser = lanczosSerie(0, x, 1.000000000190015);
        return -tmp + Math.log(2.5066282746310005 * ser / x);
    }

    static double gSerie(double a, double x, double ap, double sum, double del, int it) {
        double ap2 = ap + 1;
        double del2 = del * x / ap2;
        double sum2 = sum + del2;
        if (Math.abs(del2) < Math.abs(sum2) * 1e-15 || it >= 1000) return sum2;
        return gSerie(a, x, ap2, sum2, del2, it + 1);
    }

    static double gFraccion(double a, double x, int i, double b, double c, double d, double h) {
        double an = -i * (i - a);
        double b2 = b + 2;
        double d2 = an * d + b2;
        if (Math.abs(d2) < 1e-300) d2 = 1e-300;
        double c2 = b2 + an / c;
        if (Math.abs(c2) < 1e-300) c2 = 1e-300;
        d2 = 1 / d2;
        double del = d2 * c2;
        double h2 = h * del;
        if (Math.abs(del - 1) < 1e-15 || i >= 1000) return h2;
        return gFraccion(a, x, i + 1, b2, c2, d2, h2);
    }

    static double gammaP(double a, double x) {
        if (x <= 0) return 0;
        double factor = Math.exp(-x + a * Math.log(x) - lnGamma(a));
        if (x < a + 1) {
            return gSerie(a, x, a, 1 / a, 1 / a, 0) * factor;
        }
        double b = x + 1 - a;
        double d = 1 / b;
        return 1 - factor * gFraccion(a, x, 1, b, 1e300, d, d);
    }

    static double chi2Cdf(double x, int k) {
        return gammaP(k / 2.0, x / 2.0);
    }

    static double limiteSuperior(double p, int k, double hi) {
        return (chi2Cdf(hi, k) < p) ? limiteSuperior(p, k, hi * 2) : hi;
    }

    static double biseccion(double p, int k, double lo, double hi, int it) {
        double mid = (lo + hi) / 2;
        if (it == 0) return mid;
        return (chi2Cdf(mid, k) < p)
                ? biseccion(p, k, mid, hi, it - 1)
                : biseccion(p, k, lo, mid, it - 1);
    }

    static double chi2Inv(double p, int k) {
        double hi = limiteSuperior(p, k, Math.max(10, k * 10.0));
        return biseccion(p, k, 0, hi, 200);
    }

    // ================= SALIDA (recursiva) =================
    static void imprimir(double[] r, int i) {
        if (i == r.length) return;
        System.out.printf("%4d  %.5f%n", i + 1, r[i]);
        imprimir(r, i + 1);
    }

    // ================= EJECUTA GENERADOR + PRUEBA PARA UN VALOR DE a =================
    static void ejecutar(String titulo, long x0, long a, long m, long g, int n, double alfa) {
        System.out.println("\n==================================================");
        System.out.println(titulo);
        System.out.println("==================================================");

        if (a >= m)
            System.out.println("Aviso: a >= m; se recomienda un k menor o un g mayor.");

        double[] r = new double[n];
        generar(r, 0, x0, a, m);

        System.out.println("Parametros: X0=" + x0 + "  a=" + a + "  m=" + m);
        System.out.println("Periodo maximo N = 2^(g-2) = " + (1L << (g - 2)));
        System.out.println("\n   i  r_i");
        imprimir(r, 0);

        double var = varianza(r);
        int gl = n - 1;
        double li = chi2Inv(alfa / 2, gl) / (12.0 * gl);
        double ls = chi2Inv(1 - alfa / 2, gl) / (12.0 * gl);

        System.out.println("\n--- Prueba de varianza ---");
        System.out.println("H0: varianza = 1/12 = " + 1.0 / 12);
        System.out.printf("V(r) = %.6f%n", var);
        System.out.printf("LI   = %.6f%n", li);
        System.out.printf("LS   = %.6f%n", ls);
        if (var >= li && var <= ls)
            System.out.println("Resultado: NO se rechaza H0 (la varianza es 1/12).");
        else
            System.out.println("Resultado: SE RECHAZA H0 (la varianza no es 1/12).");
    }

    // ================= PROGRAMA PRINCIPAL =================
    public static void main(String[] args) {
        System.out.println("=== Algoritmo congruencial multiplicativo ===");

        long x0 = leerLong("Semilla X0 (entero impar > 0): ",
                v -> v > 0 && v % 2 == 1, "X0 debe ser un entero impar mayor que 0.");
        long k = leerLong("Valor de k (entero >= 0): ",
                v -> v >= 0, "k debe ser entero mayor o igual que 0.");
        long g = leerLong("Valor de g (m = 2^g, entre 3 y 31): ",
                v -> v >= 3 && v <= 31, "g debe estar entre 3 y 31.");
        int n = (int) leerLong("Cantidad de numeros n (>= 2): ",
                v -> v >= 2 && v <= 5000, "n debe estar entre 2 y 5000.");
        double alfa = leerDouble("Nivel de significancia alfa (ej. 0.05): ",
                v -> v > 0 && v < 1, "alfa debe estar entre 0 y 1.");

        long m = 1L << g;
        long a1 = 3 + 8 * k;
        long a2 = 5 + 8 * k;

        ejecutar("RESULTADO CON a = 3 + 8k", x0, a1, m, g, n, alfa);
        ejecutar("RESULTADO CON a = 5 + 8k", x0, a2, m, g, n, alfa);
    }
}
  
