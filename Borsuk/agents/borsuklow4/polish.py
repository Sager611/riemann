"""Keep checkers identical; change only generator annealing schedule."""

import subprocess as sp

from build import BIN, OLD


def build():
    edits = {
        "mesh": [
            (
                "double T=optimise(C,K,X,e,sl,o,false);",
                """double T=optimise(C,K,X,e,sl,o,false);
        for(double temp:{6000.,12000.,24000.}){
            Opt a{240,0.3*temp,temp,0.0015*6000/temp,0.04,0.001,60,0};
            auto old=X;auto u=e;auto s=sl;
            double v=optimise(C,K,X,e,sl,a,false);
            if(v<T)T=v;else {X=old;e=u;sl=s;}
        }""",
            ),
            ("T=%.4f", "T=%.7f"),
        ],
        "box": [
            ("60),60,3000,0.003,0.15,0.01,50", "40),3000,14000,0.00034,0.03,0.0003,50"),
            ("45),100,3000,0.003,0.15,0.01,30", "55),2500,14000,0.0004,0.03,0.0003,30"),
            (
                '100),300,3000,evd("LRI",0.0015),0.1,0.005',
                '90),1400,15000,evd("LRI",0.00045),0.03,0.0003',
            ),
        ],
    }
    for name, pairs in edits.items():
        src = (OLD / "gen" / (name + ".cpp")).read_text()
        for a, b in pairs:
            assert src.count(a) == 1
            src = src.replace(a, b)
        f = BIN / ("p" + name + ".cpp")
        f.write_text(src)
        sp.run(
            [
                "clang++",
                "-O3",
                "-march=native",
                "-ffast-math",
                "-std=c++17",
                "-w",
                "-I",
                str(OLD / "gen"),
                str(f),
                "-o",
                str(BIN / ("p" + name)),
            ],
            check=True,
        )


if __name__ == "__main__":
    build()
