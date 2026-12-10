#include <iostream>
#include <vector>
#include <cmath>

int main() {
    std::vector<double> profile(10, 0.0);
    profile[5] = std::sin(M_PI / 2.0);
    std::cout << "Ambiente C++ attivo! Valore di test: " << profile[5] << std::endl;
    return 0;
}