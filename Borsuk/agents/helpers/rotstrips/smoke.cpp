#include "tiles.hpp"
#include <cassert>

int main() {
    const auto tiles = rings::tiles();
    assert(tiles.size()==8);
    constexpr long long inf=1000000*rings::D;
    long long max=0;
    for (const auto& t: tiles) {
        assert(t.boxes.size()==128);
        for (const auto* f: {&t.north,&t.south}) {
            assert(f->size()==512 && f->front().u==inf);
            for (const auto p: *f)
                for (auto v: {p.u,p.v})
                    if (v!=inf) {
                        if (v<0) v=-v;
                        if (max<v) max=v;
                    }
        }
        for (const auto b: t.boxes)
            assert(b.lo<=b.hi && 0<b.s && b.s<=rings::D/2);
    }
    assert(max==591205829922LL);
}
