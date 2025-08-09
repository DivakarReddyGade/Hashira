#include <bits/stdc++.h>
#include "json.hpp"
using namespace std;
using json = nlohmann::json;

long long decodeY(int base, const string &value) {
    long long result = 0;
    for (char ch : value) {
        int digit = isdigit(ch) ? ch - '0' : toupper(ch) - 'A' + 10;
        result = result * base + digit;
    }
    return result;
}

vector<long long> gaussianSolve(vector<vector<long long>> mat) {
    int n = mat.size(), m = mat[0].size() - 1;
    for (int i = 0; i < n; i++) {
        int maxRow = i;
        for (int k = i + 1; k < n; k++)
            if (fabs(mat[k][i]) > fabs(mat[maxRow][i])) maxRow = k;
        swap(mat[i], mat[maxRow]);
        long long pivot = mat[i][i];
        if (fabs(pivot) < 1e-12) continue;
        for (int j = i; j <= m; j++) mat[i][j] /= pivot;
        for (int k = 0; k < n; k++) if (k != i) {
            long long factor = mat[k][i];
            for (int j = i; j <= m; j++) mat[k][j] -= factor * mat[i][j];
        }
    }
    vector<long long> res(m);
    for (int i = 0; i < m; i++) res[i] = mat[i][m];
    return res;
}

int main() {
    ifstream file("input.json");
    json data; file >> data; file.close();

    int n = data["keys"]["n"];
    int k = data["keys"]["k"];

    vector<pair<long long, long long>> points;
    for (auto& [xStr, obj] : data.items()) {
        if (xStr == "keys") continue;
        points.push_back({
            stod(xStr),
            (long long)decodeY(stoi(obj["base"].get<string>()), obj["value"])
        });
    }
    sort(points.begin(), points.end());

    // Build A (n x k) and y (n)
    vector<vector<long long>> A(n, vector<long long>(k));
    vector<long long> y(n);
    for (int i = 0; i < n; i++) {
        long long xi = points[i].first;
        for (int j = 0; j < k; j++) A[i][j] = pow(xi, k - j - 1);
        y[i] = points[i].second;
    }

    // Build ATA and ATy for least squares
    vector<vector<long long>> ATA(k, vector<long long>(k, 0.0));
    vector<long long> ATy(k, 0.0);
    for (int i = 0; i < k; i++) {
        for (int j = 0; j < k; j++)
            for (int t = 0; t < n; t++)
                ATA[i][j] += A[t][i] * A[t][j];
        for (int t = 0; t < n; t++)
            ATy[i] += A[t][i] * y[t];
    }

    // Solve
    vector<vector<long long>> aug(k, vector<long long>(k + 1));
    for (int i = 0; i < k; i++) {
        for (int j = 0; j < k; j++) aug[i][j] = ATA[i][j];
        aug[i][k] = ATy[i];
    }
    vector<long long> coeffs = gaussianSolve(aug);

    cout << fixed << setprecision(6) << coeffs.back() << endl;
}
