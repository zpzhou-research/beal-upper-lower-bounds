// Each row (z,g,A,D,N) asks whether z^p - (A+D*i)^g is a (9-g)-th power.
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using I = int64_t;
static_assert(numeric_limits<int>::digits >= 31, "Use a 32-bit or wider int");
struct Rule { int q; vector<bool> ok; };

// Keep the signed decimal inputs as strings. Only their residues are needed.
int reduce(const string& s, int q) {
    if (s.empty() || s == "-") throw runtime_error("missing digits");
    int t = 0;
    for (size_t i = (s[0] == '-'); i < s.size(); ++i) {
        if (s[i] < '0' || s[i] > '9') throw runtime_error("bad integer");
        t = (10*t + s[i] - '0') % q;
    }
    return s[0] == '-' ? (q-t)%q : t;
}

int power(int a, int g, int q) {
    int t = 1;
    for (int j = 0; j < g; ++j) t = t*a % q;
    return t;
}

bool prime(int q) {
    for (int t = 2; t*t <= q; ++t)
        if (q%t == 0) return false;
    return q >= 2;
}

// The only tests used for exponent h. Each prime is used at most once.
vector<int> primes(int h) {
    vector<int> result;
    for (int q = h+1; q < 600; q += h)
        if (prime(q)) result.push_back(q);
    return result;
}

// Visit all i = u + M*j below N, with j >= 0. Return -1 only after
// excluding every index. Any surviving index stops the computation.
I visit(const vector<Rule>& rules, size_t k, I u, I M, I N) {
    if (k == rules.size()) return u;
    const Rule& rule = rules[k];
    // When M*q >= N each child has at most one index. Test these
    // indices directly without forming another step or recursive call.
    if (M > (N-1)/rule.q) {
        for (I i = u; i < N; i += M) {
            size_t j = k;
            while (j < rules.size() && rules[j].ok[i % rules[j].q]) ++j;
            if (j == rules.size()) return i;
        }
        return -1;
    }
    // Here step < N < 2^48. Writing j = r + q*l with 0 <= r < q
    // partitions this progression into disjoint classes starting at u+M*r.
    const I step = M * rule.q;
    for (I v = u; v < N && v < u+step; v += M) {
        if (!rule.ok[v % rule.q]) continue;
        I found = visit(rules, k+1, v, step, N);
        if (found != -1) return found;
    }
    return -1;
}

I check(int p, string z, int g, string a, string d, I N) {
    const int h = 9-g;
    vector<Rule> rules;
    for (int q : primes(h)) {
        const int Z = power(reduce(z,q), p, q);
        const int A = reduce(a,q), D = reduce(d,q);
        vector<bool> powers(q), ok(q);
        for (int j = 0; j < q; ++j) powers[power(j,h,q)] = true;
        int count = 0;
        for (int j = 0; j < q; ++j) {
            int t = (Z + q - power((A+D*j)%q, g, q)) % q;
            ok[j] = powers[t];
            if (ok[j]) ++count;
        }
        // Empty tables exclude the row. Full tables impose no condition.
        if (count == 0) return -1;
        if (count < q) rules.push_back({q,ok});
    }
    return visit(rules, 0, 0, 1, N);
}

#ifndef TESTING
int verify_lists() {
    struct Case { int p, rows; I indices; };
    const Case cases[] = {{11,17688,16158149889869LL}, {13,2650,1115831096166LL},
                          {17,333,269545891455LL}, {19,4,6}, {23,0,0}};
    auto start = chrono::steady_clock::now();
    for (auto [p, rows, indices] : cases) {
        string path = "lists/" + to_string(p) + ".txt";
        ifstream f(path);
        if (!f) throw runtime_error("cannot open " + path);
        I total = 0;
        for (int i = 1; i <= rows; ++i) {
            string line, z, exponent, a, d, extra;
            I N;
            const string location = path + " row " + to_string(i);
            if (!getline(f, line)) throw runtime_error("missing " + location);
            istringstream row(line);
            if (!(row >> z >> exponent >> a >> d >> N) || row >> extra ||
                (exponent != "4" && exponent != "5") || N <= 0 || N >= (I(1)<<48) ||
                d[0] == '-' || d.find_first_not_of('0') == string::npos)
                throw runtime_error("invalid " + location);
            const int g = stoi(exponent);
            I index;
            try {
                index = check(p,z,g,a,d,N);
            } catch (const runtime_error& error) {
                throw runtime_error(location + " " + error.what());
            }
            if (index != -1) {
                cerr << "UNRESOLVED p=" << p << " row=" << i << " index=" << index << endl;
                return 1;
            }
            total += N;
            if (i%1000 == 0) {
                auto elapsed = chrono::steady_clock::now() - start;
                cerr << "p=" << p << " rows=" << i << "/" << rows
                     << " elapsed=" << chrono::duration_cast<chrono::seconds>(elapsed).count() << "s\n";
            }
        }
        string extra;
        if (f >> extra || f.bad() || !f.eof() || total != indices)
            throw runtime_error(path + " row count or length mismatch");
        cout << "p=" << p << " rows=" << rows << " indices=" << total << " survivors=0" << endl;
    }
    return 0;
}

int main() {
    try {
        return verify_lists();
    } catch (const exception& error) {
        cerr << error.what() << endl;
        return 1;
    }
}
#endif
