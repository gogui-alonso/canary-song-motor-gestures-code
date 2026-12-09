/*
 * rk4.c - one step of the classical 4th-order Runge-Kutta method.
 *
 * Advances the state h[0..n-1] of the system
 *     dh/dt = f(t, h)
 * from time t to t+dt. Written from the textbook formulas:
 *     k1 = f(t, h)                   k2 = f(t+dt/2, h + dt/2*k1)
 *     k3 = f(t+dt/2, h + dt/2*k2)    k4 = f(t+dt, h + dt*k3)
 *     h  <- h + dt/6 * (k1 + 2*k2 + 2*k3 + k4)
 *
 * deri(n, h, dh, t) reads the state h and writes the derivatives into dh.
 * The number of equations n must not exceed RK4_MAXN.
 */
#include <stdio.h>
#include <stdlib.h>

#define RK4_MAXN 260

void rk4(void deri(int, double[], double[], double),
         double h[], int n, double t, double dt)
{
    double k1[RK4_MAXN], k2[RK4_MAXN], k3[RK4_MAXN], k4[RK4_MAXN], y[RK4_MAXN];
    const double dt2 = dt / 2.0, dt6 = dt / 6.0;
    int i;

    if (n > RK4_MAXN) {
        fprintf(stderr, "rk4: n=%d exceeds RK4_MAXN=%d\n", n, RK4_MAXN);
        exit(1);
    }

    for (i = 0; i < n; i++) y[i] = h[i];
    deri(n, y, k1, t);

    for (i = 0; i < n; i++) y[i] = h[i] + dt2 * k1[i];
    deri(n, y, k2, t + dt2);

    for (i = 0; i < n; i++) y[i] = h[i] + dt2 * k2[i];
    deri(n, y, k3, t + dt2);

    for (i = 0; i < n; i++) y[i] = h[i] + dt * k3[i];
    deri(n, y, k4, t + dt);

    for (i = 0; i < n; i++)
        h[i] = h[i] + dt6 * (2.0 * (k2[i] + k3[i]) + k1[i] + k4[i]);
}
