// Reference enumerator for the wheel mask in PivotProof.lean. C++17 + GMP.
// Read seven nonnegative block sizes per line. Print them and the exact count.
// No W table is opened. --cliques FILE optionally supplies P(0)..P(19).
// Recursion can be expensive. Give it a short input file for spot checks.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <gmpxx.h>

namespace {
constexpr int cap = 19;
using Mask = std::uint32_t;
using Rows = std::array<Mask, cap>;
using Shape = std::array<int, 7>;

Mask bit(int i) { return Mask(1) << i; }
int sizeOf(Mask s) { return __builtin_popcount(s); }
int first(Mask s) { return __builtin_ctz(s); }
Mask removeBit(Mask s, int i) {
    const Mask before = bit(i) - 1;
    return (s & before) | ((s >> 1) & ~before);
}

struct State {
    int n = 0;
    Rows may{}, must{};
    bool operator==(const State& other) const {
        return n == other.n && may == other.may && must == other.must;
    }
    std::size_t hash() const {
        std::uint64_t h = n;
        for (int i=0; i<n; ++i) {
            std::uint64_t pair = (std::uint64_t(may[i]) << 19) | must[i];
            h ^= pair + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        }
        h ^= h >> 33;
        h *= 0xff51afd7ed558ccdULL;
        return h ^ (h >> 33);
    }
};

State wheel(const Shape& counts) {
    State q;
    std::array<int,cap> group{};
    for (int a=0; a<7; ++a) {
        if (counts[a] < 0 || counts[a] > cap-q.n)
            throw std::runtime_error("expected nonnegative sizes with total at most 19");
        for (int j=0; j<counts[a]; ++j) group[q.n++] = a;
    }
    for (int i=0; i<q.n; ++i) for (int j=0; j<q.n; ++j) {
        if (i==j) continue;
        int a=group[i], b=group[j];
        bool next = (a+1==b || b+1==a || (a==1 && b==6));
        if (a==b || a==0 || (a%2==1 && b!=0 && next))
            q.may[i] |= bit(j);
    }
    return q;
}

Rows transpose(const Rows& relation, int n) {
    Rows r{};
    for (int i=0; i<n; ++i)
        for (Mask s=relation[i]; s; s&=s-1) r[first(s)] |= bit(i);
    return r;
}

// Induced subproblem, keeping the labels in their old relative order.
State induced(const State& q, Mask keep) {
    State result;
    for (Mask s=keep; s; s&=s-1) {
        int i=first(s), v=result.n++, w=0;
        for (Mask t=keep; t; t&=t-1, ++w) {
            Mask x=bit(first(t));
            if (q.may[i] & x) result.may[v] |= bit(w);
            if (q.must[i] & x) result.must[v] |= bit(w);
        }
    }
    return result;
}

// Transposing i and j must preserve both masks, including the two internal arcs.
// Products of these transpositions permute a whole class freely.
bool twins(const Rows& out, const Rows& in, int i, int j) {
    Mask outside = ~(bit(i)|bit(j));
    return (((out[i]^out[j]) | (in[i]^in[j])) & outside)==0 &&
           bool(out[i]&bit(j))==bool(out[j]&bit(i));
}

struct Cached {
    State key;
    mpz_class answer;
};

class Counter {
    // Cache eviction cannot change a count. Every hit checks the complete masks.
    std::vector<Cached> memo;
    std::array<mpz_class,cap+1> unrestricted{};
    unsigned long choose[cap+1][cap+1]{};

    struct Class {
        Mask members;
        bool down, up;
    };

    mpz_class count(const State& q) {
        if (q.n < 2) return 1;
        const Mask all = bit(q.n)-1;
        bool complete = true;
        for (int i=0; i<q.n; ++i) {
            if (q.must[i] & ~q.may[i]) return 0;
            if (q.must[i] || q.may[i] != (all^bit(i))) complete=false;
        }
        if (complete && unrestricted[q.n] != 0) return unrestricted[q.n];

        Cached& slot = memo[q.hash() % memo.size()];
        if (slot.key == q) return slot.answer;
        const Rows incoming=transpose(q.may,q.n);
        const Rows forced=transpose(q.must,q.n);
        auto remember = [&](const mpz_class& value) -> mpz_class {
            slot.key = q;
            slot.answer = value;
            if (complete) unrestricted[q.n] = value;
            return value;
        };

        // Components of the undirected support cannot communicate.
        Mask reached=1, todo=1;
        while (todo) {
            int i=first(todo);
            todo &= todo-1;
            Mask added=(incoming[i]|q.may[i]) & ~reached;
            todo |= added;
            reached |= added;
        }
        if (reached != all) {
            mpz_class a=count(induced(q,reached));
            mpz_class b=count(induced(q,all^reached));
            return remember(a*b);
        }

        // Prefer pivots with few free incident arcs. The cost is only a heuristic.
        int v=0, best=2*cap+1;
        for (int i=0; i<q.n; ++i) {
            if (q.must[i]&forced[i]) return 0;
            Mask free = all & ~(q.must[i]|forced[i]);
            int score=sizeOf(free & incoming[i])+sizeOf(free & q.may[i]);
            if (score<best) { best=score; v=i; }
        }
        std::array<Class,cap> groups{};
        int ng=0;
        Mask todoGroups=(incoming[v]|q.may[v]) & ~(q.must[v]|forced[v]);
        while (todoGroups) {
            int i=first(todoGroups);
            Mask members=bit(i);
            for (Mask s=todoGroups & ~members; s; s&=s-1) {
                int j=first(s);
                if (twins(q.may,incoming,i,j) && twins(q.must,forced,i,j))
                    members |= bit(j);
            }
            groups[ng++] = {members, bool(incoming[v]&bit(i)), bool(q.may[v]&bit(i))};
            todoGroups &= ~members;
        }
        mpz_class result=0;
        // D and U are the strict predecessors and successors of v. Process a
        // representative of each class split with its labelled multiplicity.
        auto visit = [&](auto&& recurse, int index, Mask D, Mask U, unsigned long mult) -> void {
            if (index < ng) {
                const Class& c=groups[index];
                int k=sizeOf(c.members);
                Mask down=0;
                for (int d=0; d<=(c.down ? k : 0); ++d) {
                    Mask up=0;
                    for (int u=0; u<=(c.up ? k-d : 0); ++u) {
                        // The total multiplicity is bounded by 3^18.
                        recurse(recurse,index+1,D|down,U|up,mult*choose[k][d]*choose[k-d][u]);
                        if (u<k-d) up |= bit(first(c.members & ~(down|up)));
                    }
                    if (d<k) down |= bit(first(c.members & ~down));
                }
                return;
            }

            State sub;
            sub.n=q.n-1;
            for (int i=0; i<q.n; ++i) if (i!=v) {
                Mask allowed=q.may[i], required=q.must[i];
                // D is downward closed, U upward closed, and D x U forced.
                if (!(bit(i)&D)) allowed &= ~D;
                else required |= U;
                if (bit(i)&U) allowed &= U;
                int a=i-(i>v);
                sub.may[a]=removeBit(allowed,v);
                sub.must[a]=removeBit(required,v);
                if (sub.must[a] & ~sub.may[a]) return;
            }
            mpz_class child=count(sub);
            result += child*mult;
        };
        visit(visit,0,forced[v],q.must[v],1);
        return remember(result);
    }

public:
    Counter() : memo(1u<<18) {
        for (int i=0; i<=cap; ++i) {
            choose[i][0]=choose[i][i]=1;
            for (int j=1; j<i; ++j) choose[i][j]=choose[i-1][j-1]+choose[i-1][j];
        }
    }
    void loadCliques(const std::string& path) {
        std::ifstream f(path);
        if (!f) throw std::runtime_error("cannot open earlier-minima.in");
        for (int n=0; n<=cap; ++n) {
            std::string line;
            if (!std::getline(f,line)) throw std::runtime_error("missing lower order");
            std::istringstream in(line);
            mpz_class x, sum=0;
            for (int k=0; k<=n; ++k) {
                if (!(in >> x) || x<0) throw std::runtime_error("invalid minimum layer");
                sum+=x;
            }
            std::string extra;
            if ((in >> extra) || sum<=0) throw std::runtime_error("invalid row length or sum");
            unrestricted[n]=sum;
        }
    }
    mpz_class operator()(const Shape& k) { return count(wheel(k)); }
};
} // namespace

int main(int argc, char** argv) try {
    Counter solve;
    if (argc == 3 && std::string(argv[1])=="--cliques") solve.loadCliques(argv[2]);
    else if (argc!=1) throw std::runtime_error("usage: count_wheel [--cliques earlier-minima.in] < shapes.in");
    std::string line;
    while (std::getline(std::cin,line)) {
        std::istringstream in(line);
        in >> std::ws;
        if (in.eof()) continue;
        Shape k{};
        for (int& v : k)
            if (!(in >> v)) throw std::runtime_error("expected seven integers");
        std::string extra;
        if (in >> extra) throw std::runtime_error("unexpected column (omit the count)");
        mpz_class result=solve(k);
        for (int v : k) std::cout << v << ' ';
        std::cout << result << std::endl;
    }
    if (!std::cin.eof()) throw std::runtime_error("error reading input");
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
