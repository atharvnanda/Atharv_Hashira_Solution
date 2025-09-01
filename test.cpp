#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>
#include <algorithm>
#include "json.hpp"

using nlohmann::json;
using namespace std;

// Convert number in given base to decimal
long long baseToDecimal(const string& value, int base) {
    long long result = 0;
    for (char c : value) {
        int digit;
        if (isdigit(c)) digit = c - '0';
        else digit = 10 + (tolower(c) - 'a'); // handle bases > 10
        result = result * base + digit;
    }
    return result;
}

// Solve polynomial constant term from JSON input
long long solvePolynomial(const json& j) {
    int n = j["keys"]["n"];
    int k = j["keys"]["k"];
    int degree = k - 1;

    // Collect first k points
    vector<pair<long long,long long>> points;
    for (int i = 1; i <= k; i++) {
        string key = to_string(i);
        int base = stoi(j[key]["base"].get<string>());
        string val = j[key]["value"].get<string>();
        long long y = baseToDecimal(val, base);
        points.push_back({i, y}); // use index as x
    }

    // Build system Ax = b
    vector<vector<double>> A(k, vector<double>(k));
    vector<double> b(k);

    for (int i = 0; i < k; i++) {
        long long x = points[i].first;
        long long y = points[i].second;
        b[i] = y;
        for (int j = 0; j <= degree; j++) {
            A[i][j] = pow(x, degree - j);
        }
    }

    // Gaussian elimination
    for (int i = 0; i < k; i++) {
        int pivot = i;
        for (int r = i+1; r < k; r++)
            if (fabs(A[r][i]) > fabs(A[pivot][i])) pivot = r;
        swap(A[i], A[pivot]);
        swap(b[i], b[pivot]);

        double diag = A[i][i];
        for (int c = 0; c < k; c++) A[i][c] /= diag;
        b[i] /= diag;

        for (int r = 0; r < k; r++) {
            if (r == i) continue;
            double factor = A[r][i];
            for (int c = 0; c < k; c++) A[r][c] -= factor * A[i][c];
            b[r] -= factor * b[i];
        }
    }

    return (long long) round(b[degree]); // constant term
}

int main(int argc, char* argv[]) {
    json j;

    if (argc > 1) {
        // Input from file
        ifstream in(argv[1]);
        if (!in) {
            cerr << "Could not open file: " << argv[1] << "\n";
            return 1;
        }
        in >> j;
    } else {
        // Input from stdin (for online judges/test runners)
        cin >> j;
    }

    cout << solvePolynomial(j) << endl;
    return 0;
}
