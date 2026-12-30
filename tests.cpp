// Compare the recursive sieve with direct enumeration on small inputs.
#define TESTING
#include "verify.cpp"
#include <random>
#include <cassert>
#ifdef NDEBUG
#error Compile the tests with assertions enabled.
#endif

// Obtain both prime lists without using the trial-division routine.
vector<int> reference_primes(int h) {
    vector<bool> composite(600);
    vector<int> result;
    for (int q = 2; q < 600; ++q) {
        if (composite[q]) continue;
        for (int j = q+q; j < 600; j += q) composite[j] = true;
        if (q%h == 1) result.push_back(q);
    }
    return result;
}

I exact_power(I x, int g) {
    I t = 1;
    for (int j = 0; j < g; ++j) t *= x;
    return t;
}

// For the short rows below |z| <= 25, p = 11 and |A+Di| < 600.
// Computing both powers before reduction fits in a signed 64-bit integer.
bool passes_directly(I R, int h, const vector<int>& qs) {
    for (int q : qs) {
        I residue = (R%q + q)%q;
        int j = 0;
        while (j < q && exact_power(j,h)%q != residue) ++j;
        if (j == q) return false;
    }
    return true;
}

void check_rows(mt19937_64& rng) {
    for (int g : {4,5}) {
        int h = 9-g;
        auto qs = reference_primes(h);
        assert(qs == primes(h));
        for (int trial = 0; trial < 100; ++trial) {
            I z = I(rng()%51)-25;
            I A = I(rng()%101)-50;
            I D = 1+rng()%10;
            I N = 1+rng()%50;
            I found = check(11,to_string(z),g,to_string(A),to_string(D),N);
            bool any = false;
            for (I i = 0; i < N; ++i) {
                I R = exact_power(z,11) - exact_power(A+D*i,g);
                bool pass = passes_directly(R,h,qs);
                if (found == i) assert(pass);
                if (pass) any = true;
            }
            if (any) assert(found >= 0 && found < N);
            else assert(found == -1);
        }
    }
    cout << "Both prime lists and 200 short rows OK" << endl;
}

// Require the last index modulo each prime. Their product exceeds N,
// so this index is the only one that can pass every test.
void check_endpoint() {
    const I N = (I(1)<<48)-1;
    vector<Rule> rules;
    for (int q : reference_primes(5)) {
        vector<bool> ok(q);
        ok[(N-1)%q] = true;
        rules.push_back({q,ok});
    }
    assert(visit(rules,0,0,1,N) == N-1);
    assert(visit(rules,0,0,1,N-1) == -1);
    cout << "Endpoint near 2^48 OK" << endl;
}

void check_example() {
    ifstream f("lists/19.txt");
    vector<int> residues;
    for (int row = 0; row < 4; ++row) {
        I z, A, D, N;
        int g;
        assert(f >> z >> g >> A >> D >> N);
        assert(g == 4 && N == (row == 3 ? 3 : 1));
        assert(-319 <= z && z <= 319 && A > 0 && A < (I(1)<<40));
        assert(D > 0 && D <= (I(1)<<41));
        for (I i = 0; i < N; ++i) {
            I Z = 1;
            for (int j = 0; j < 19; ++j) Z = (Z*z)%31;
            I R = Z - exact_power((A+D*i)%31,4);
            residues.push_back((R%31+31)%31);
            assert(!passes_directly(R,5,{31}));
        }
    }
    assert((residues == vector<int>{4,10,9,2,24,18}));
    cout << "All six indices for p=19 excluded modulo 31" << endl;
}

int main() {
    mt19937_64 rng(12221);
    for (int trial = 0; trial < 5000; ++trial) {
        int count = rng()%12;
        vector<Rule> rules;
        for (int k = 0; k < count; ++k) {
            int q = 2 + rng()%28;  // Composite and repeated moduli are allowed.
            vector<bool> ok(q);
            for (int j = 0; j < q; ++j) ok[j] = rng()%2;
            rules.push_back({q,ok});
        }
        I N = 1 + rng()%2000;
        I found = visit(rules,0,0,1,N);
        auto passes = [&](I i) {
            for (auto& rule : rules)
                if (!rule.ok[i % rule.q]) return false;
            return true;
        };
        if (found >= 0) {
            assert(found < N && passes(found));
        } else {
            for (I j = 0; j < N; ++j) assert(!passes(j));
        }
    }
    cout << "5000 direct comparisons OK" << endl;

    // p=1 supplies identities with a known witness at the first or last index.
    for (int g : {4,5}) for (int x : {-23,3,111})
    for (int y : {-5,10,23}) for (int i : {0,32}) {
        I z = I(x)*x*x*x + I(y)*y*y*y*y;
        I A = (g == 4 ? x : y) - i*13;
        I witness = check(1,to_string(z),g,to_string(A),"13",33);
        assert(witness >= 0 && witness < 33);
    }
    cout << "36 positive controls OK" << endl;
    check_rows(rng);
    check_endpoint();
    check_example();
}
