#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>

struct Parameters {
    double Gamma;       // suspension damping
    double alpha0;
    double delta0;
    double etaAlpha;
    double etaDelta;
    double k;
    double N;
    double A0;
};

struct Status {
    std::vector<double> H;
    std::vector<double> Z;
    std::vector<double> V;
};

struct FourierModes {
    double A;       // Amplitude
    double phi;     // Phase
};

std::vector<double> first_derivative(const std::vector<double>& f, double dx, int N) {
    std::vector<double> df(N, 0.0);

    for (int i = 0; i < N; i++){
        df[i] = (f[(i + 1) % N] - f[(i - 1 + N) % N]) / (2.0 * dx);
    };

    return df;
}

std::vector<double> second_derivative(const std::vector<double>& f, double dx, int N) {
    std::vector<double> ddf(N, 0.0);

    for (int i = 0; i < N; i++){
        ddf[i] = (f[(i + 1) % N] - 2.0 * f[i] + f[(i - 1 + N) % N]) / (dx * dx);
    };

    return ddf;
}

Status time_derivative(const Status& s, const Parameters& p, double dx, int N) {
    std::vector<double> dH = first_derivative(s.H, dx, N);
    std::vector<double> ddH = second_derivative(s.H, dx, N);
    std::vector<double> dZ = first_derivative(s.Z, dx, N);
    std::vector<double> ddZ = first_derivative(dZ, dx, N);
    std::vector<double> dV = first_derivative(s.V, dx, N);
    
    Status ds;
    ds.H.resize(N, 0.0);
    ds.Z.resize(N, 0.0);
    ds.V.resize(N, 0.0);

    double alpha;
    double delta;
    
    for (int i = 0; i < N; i++){
        double Fnormal = 1.0 + s.H[i] - s.Z[i];
        delta = p.delta0 * std::exp(p.etaDelta * s.H[i]);
        
        alpha = 0.0;

        // in linear regime this is always true
        if (Fnormal > 0.0) {
            alpha = p.alpha0 * std::exp(p.etaAlpha * s.H[i]);
        };

        ds.H[i] = (delta) * ddH[i] - (alpha) * (1 + s.H[i] - s.Z[i]);
        ds.Z[i] = s.V[i];
        ds.V[i] = -2.0 * dV[i] - ddZ[i] - 2.0 * p.Gamma * (s.V[i] + dZ[i] - ds.H[i] - dH[i]) - (s.Z[i] - s.H[i]);
    };
    
    return ds;
}

// useful for RK4 integration
Status combine_states(const Status& a, const Status& b, double factor){
    int N = a.H.size();

    Status comb;
    comb.H.resize(N, 0.0);
    comb.Z.resize(N, 0.0);
    comb.V.resize(N, 0.0);

    for (int i = 0; i < N; i++){
        comb.H[i] = a.H[i] + factor * b.H[i];
        comb.Z[i] = a.Z[i] + factor * b.Z[i];
        comb.V[i] = a.V[i] + factor * b.V[i];
    }

    return comb;
};

// comment: explicit Euler integration is unstable
Status integrate_RK4(const Status& s, const Parameters& p, double dt, double dx, int N){
    Status k1, k2, k3, k4;
    Status s_new;
    s_new.H.resize(N, 0.0);
    s_new.Z.resize(N, 0.0);
    s_new.V.resize(N, 0.0);

    k1 = time_derivative(s, p, dx, N);
    k2 = time_derivative(combine_states(s, k1, 0.5 * dt), p, dx, N);
    k3 = time_derivative(combine_states(s, k2, 0.5 * dt), p, dx, N);
    k4 = time_derivative(combine_states(s, k3, dt), p, dx, N);

    s_new = combine_states(s, k1, dt / 6.0);
    s_new = combine_states(s_new, k2, dt / 3.0);
    s_new = combine_states(s_new, k3, dt / 3.0);
    s_new = combine_states(s_new, k4, dt / 6.0);

    return s_new;
};

FourierModes compute_Fourier(const std::vector<double>& H, const std::vector<double>& x, double k){
    int N = H.size();

    FourierModes fm;
    fm.A = 0.0;
    fm.phi = 0.0;

    double ac = 0.0;
    double as = 0.0;

    for (int i = 0; i < N; i++){
        ac += 2.0 / N * H[i] * cos(k * x[i]);
        as += 2.0 / N * H[i] * sin(k * x[i]);
    }

    fm.A = std::sqrt(ac * ac + as * as);
    fm.phi = std::atan2(as, ac);

    return fm;
}

int main () {
    Parameters p;

    p.Gamma = 0.10;
    p.alpha0 = 0.005;
    p.delta0 = 0.01;
    p.etaAlpha = 0.0;
    p.etaDelta = 0.0;
    p.k = 0.90;
    p.N = 64;
    p.A0 = 0.2;

    double L = 2 * M_PI / p.k;
    double dx = L / p.N;
    double dt = 0.02;
    double T_max = 1500.0;
    int n_steps = static_cast<int>(T_max / dt); // integer value of integration steps

    std::vector<double> x(p.N, 0.0);
    std::vector<double> H(p.N, 0.0);    // road surface
    std::vector<double> Z(p.N, 0.0);    // car height
    std::vector<double> V(p.N, 0.0);    // car vertical velocity

    for (int i = 0; i < p.N; i++) {
        x[i] = i * dx;
        H[i] = p.A0 * sin(p.k * x[i]);
        Z[i] = H[i];
        V[i] = 0.0;
    }

    Status s;
    s.H = H;
    s.Z = Z;
    s.V = V;

    // tests
    /*
    for (int i = 0; i < 4; i++) {
        std::cout << "x = " << x[i] << ", H = " << H[i] << "\n";
    };

    std::vector<double> dH = first_derivative(H, dx, p.N);
    std::vector<double> ddH = second_derivative(H, dx, p.N);

    std::vector<double> dH_exact(p.N, 0.0);
    std::vector<double> ddH_exact(p.N, 0.0);

    for (int i = 0; i < p.N; i++) {
        dH_exact[i] = p.A0 * p.k * cos(p.k * x[i]);
        ddH_exact[i] = - p.A0 * p.k * p.k * sin(p.k * x[i]);
    };

    for (int i = 0; i < p.N; i++) {
        std::cout << x[i] << ", " << dH_exact[i] << ", " << dH[i] << "\n";
    };

    for (int i = 0; i < p.N; i++) {
        std::cout << x[i] << ", " << ddH_exact[i] << ", " << ddH[i] << "\n";
    };

    Status ds = time_derivative(s, p, dx, p.N);

    for (int i = 0; i < p.N; i++) {
        std::cout << x[i] << ", " << ds.H[i] << ", " << ds.Z[i] << ", " << ds.V[i] << "\n";
    };

    for (int step = 0; step <= n_steps; step++){
        if (step % 500 == 0) {
            double H_avg = 0.0;
            double H_max = s.H[0];
            double H_min = s.H[0];

            for (int i = 0; i < p.N; i++){
                H_avg += s.H[i] / p.N;
                H_max = std::max(H_max, s.H[i]);
                H_min = std::min(H_min, s.H[i]);
            };
            double Amplitude = (H_max - H_min) / 2.0;

            std::cout << "Time = " << step * dt << ", H_avg = " << H_avg << ", Amplitude = " << Amplitude << "\n";
        };

        s = integrate_RK4(s, p, dt, dx, p.N);
    };
    */

    std::ofstream outfile("data/both-results.csv");
    if (!outfile.is_open()) {
        std::cerr << "Error: could not open both-results.csv\n";
        return 1;
    }
    outfile << "t,H_avg,A,ReSigma,c\n";

    int interval = 5000;
    double dt_out = interval * dt;
    double A_prev = 0.0;
    double phi_prev = 0.0;

    for (int step = 0; step <= n_steps; step++) {
        if (step % interval == 0) {
            double H_avg = 0.0;
            for (int i = 0; i < p.N; i++) {
                H_avg += s.H[i] / p.N;
            }

            FourierModes fm = compute_Fourier(s.H, x, p.k);

            if (step == 0) {
                A_prev = fm.A;
                phi_prev = fm.phi;
            } else {
                double t = step * dt;
                double ReSigma = std::log(fm.A / A_prev) / dt_out;

                double dphi = fm.phi - phi_prev;
                // correction to ensure phase is in (-pi, pi]
                while (dphi > M_PI) dphi -= 2.0 * M_PI;
                while (dphi < -M_PI) dphi += 2.0 * M_PI;

                double c = dphi / (p.k * dt_out);

                outfile << t << "," << H_avg << "," << fm.A << "," << ReSigma << "," << c << "\n";
                std::cout << "t = " << t
                          << ", H_avg = " << H_avg
                          << ", A = " << fm.A
                          << ", ReSigma = " << ReSigma
                          << ", c = " << c << "\n";

                A_prev = fm.A;
                phi_prev = fm.phi;
            }
        }

        if (step < n_steps) {
            s = integrate_RK4(s, p, dt, dx, p.N);
        }
    }

    outfile.close();

    return 0;
}