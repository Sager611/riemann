bash .scratch/memcap.sh 290 1200 uv run --no-project --with numpy --with scipy python Borsuk/agents/dr5/vtest.py 0.80 0.7401 0.25 0.0 40 2 1 0,2 > Borsuk/agents/dr5/out/vt_0.out 2>&1
bash .scratch/memcap.sh 290 1200 uv run --no-project --with numpy --with scipy python Borsuk/agents/dr5/vtest.py 0.80 0.7401 0.25 0.03 40 2 1 0,2 > Borsuk/agents/dr5/out/vt_1.out 2>&1
bash .scratch/memcap.sh 290 1200 uv run --no-project --with numpy --with scipy python Borsuk/agents/dr5/vtest.py 0.85 0.7401 0.25 0.0 40 2 1 0,2 > Borsuk/agents/dr5/out/vt_2.out 2>&1
bash .scratch/memcap.sh 290 1200 uv run --no-project --with numpy --with scipy python Borsuk/agents/dr5/vtest.py 0.85 0.7401 0.25 -0.03 40 2 1 0,2 > Borsuk/agents/dr5/out/vt_3.out 2>&1
bash .scratch/memcap.sh 290 1200 uv run --no-project --with numpy --with scipy python Borsuk/agents/dr5/vtest.py 0.85 0.7401 0.22 0.03 40 2 1 0,2 > Borsuk/agents/dr5/out/vt_4.out 2>&1
bash .scratch/memcap.sh 290 1200 uv run --no-project --with numpy --with scipy python Borsuk/agents/dr5/vtest.py 0.85 0.7401 0.25 0.0 40 2 1 0,2 1 > Borsuk/agents/dr5/out/vt_5.out 2>&1
