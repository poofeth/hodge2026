// Direct multiplication in the Jacobian ring over F_13.
// Input has the sextic, then P, as counts and exponent/coefficient records.
#include "rank.hpp"
#include <iostream>
#include <utility>

using namespace std;
using Power = array<int, 6>;
using Form = vector<pair<Power, int>>;
using Vector = vector<unsigned char>;

void check(bool ok) {
    if (!ok) throw runtime_error("invalid input or unexpected quotient dimension");
}
Form read_form(int degree) {
    int n;
    cin >> n;
    check(cin && n >= 0 && n <= 6188);
    Form f(n);
    for (auto &[e, c] : f) {
        int s = 0;
        for (int &i : e) {
            cin >> i;
            check(cin && i >= 0 && i <= degree);
            s += i;
        }
        cin >> c;
        check(cin && c > 0 && c < 13 && s == degree);
    }
    return f;
}
vector<Power> basis(int degree, int n) {
    vector<Power> out;
    Power e{};
    auto generate = [&](auto &self, int i, int d) -> void {
        if (i == n-1) {
            e[i] = d;
            out.push_back(e);
            return;
        }
        for (int j = 0; j <= d; ++j) {
            e[i] = j;
            self(self, i+1, d-j);
        }
    };
    generate(generate, 0, degree);
    return out;
}

struct Quotient {
    // Keep the first three exponents. The homogeneous degree determines the fourth.
    int d, n;
    vector<Vector> piv;
    vector<int> free_cols;
    int index(int a, int b, int c) const {
        auto tetra = [](int x) {return x*(x+1)*(x+2)/6;};
        return n-tetra(d-a+1) + b*(d-a+1)-b*(b-1)/2+c;
    }
    void reduce(Vector &v, bool insert = false) {
        for (int i = 0; i < n; ++i) {
            if (!v[i]) continue;
            if (piv[i].empty()) {
                if (!insert) continue;
                int u = 1;
                while (v[i]*u%13 != 1) ++u;
                for (int j = i; j < n; ++j) v[j] = v[j]*u%13;
                piv[i] = std::move(v);
                return;
            }
            int q = 13-v[i];
            for (int j = i; j < n; ++j) v[j] = (v[j]+q*piv[i][j])%13;
        }
    }
    Quotient(int degree, const Form &f) : d(degree), n((d+1)*(d+2)*(d+3)/6), piv(n) {
        // Each row is a monomial multiple of one of the four partials of G.
        auto multipliers = basis(d-5, 4);
        for (int i = 0; i < 4; ++i) {
            for (auto b : multipliers) {
                Vector v(n);
                --b[i];
                for (const auto &[a,c] : f) if (a[i]) {
                    int k = index(a[0]+b[0], a[1]+b[1], a[2]+b[2]);
                    v[k] = (v[k]+a[i]*c)%13;
                }
                reduce(v,true);
            }
        }
        for (int i = 0; i < n; ++i) if (piv[i].empty()) free_cols.push_back(i);
    }
};

int main() {
    Form f = read_form(6), p = read_form(12);
    int pure = 0;
    for (auto &[a,c] : f) if (a[4] || a[5]) {
        check((a[4] == 6 || a[5] == 6) && c == 1);
        pure |= a[4] == 6 ? 1 : 2;
    }
    check(pure == 3);
    const auto src = basis(6,6);
    Matrix rows;
    vector<int> dims;
    for (int d = 10; d <= 18; ++d) {
        Quotient q(d,f);
        dims.push_back(int(q.free_cols.size()));
        if (q.free_cols.empty()) continue;
        for (int y = 0; y < 5; ++y) {
            int z = 18-d-y;
            if (z < 0 || z > 4) continue;
            int off = int(rows.size());
            rows.resize(off+q.free_cols.size());
            for (int j = 0; j < int(src.size()); ++j) {
                const auto &b = src[j];
                Vector v(q.n);
                if (b[4] > y || b[5] > z) continue;
                for (const auto &[a,c] : p) {
                    if (a[4]+b[4] != y || a[5]+b[5] != z) continue;
                    int k = q.index(a[0]+b[0],a[1]+b[1],a[2]+b[2]);
                    v[k] = (v[k]+c)%13;
                }
                q.reduce(v);
                for (int k = 0; k < int(q.free_cols.size()); ++k)
                    rows[off+k][j] = v[q.free_cols[k]];
            }
        }
    }
    check(rows.size() == 426 && src.size() == 462);
    cout << rank13(rows) << ' ' << rows.size();
    for (int n : dims) cout << ' ' << n;
    cout << '\n';
}
