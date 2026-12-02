bash .scratch/memcap.sh 290 900 uv run --no-project --with numpy python Borsuk/agents/dr5/rule_test.py 0.25 0 0.25 0 0 150 1 > Borsuk/agents/dr5/out/rt_0.out 2>&1
bash .scratch/memcap.sh 290 900 uv run --no-project --with numpy python Borsuk/agents/dr5/rule_test.py 0.25 0 0.25 0.03 0 150 1 > Borsuk/agents/dr5/out/rt_1.out 2>&1
bash .scratch/memcap.sh 290 900 uv run --no-project --with numpy python Borsuk/agents/dr5/rule_test.py 0.25 0.25 0 0 0 150 1 > Borsuk/agents/dr5/out/rt_2.out 2>&1
bash .scratch/memcap.sh 290 900 uv run --no-project --with numpy python Borsuk/agents/dr5/rule_test.py 0.25 0.25 0 0.03 0 150 1 > Borsuk/agents/dr5/out/rt_3.out 2>&1
bash .scratch/memcap.sh 290 900 uv run --no-project --with numpy python Borsuk/agents/dr5/rule_test.py 0.25 0.3 0 0 0 150 1 > Borsuk/agents/dr5/out/rt_4.out 2>&1
bash .scratch/memcap.sh 290 900 uv run --no-project --with numpy python Borsuk/agents/dr5/rule_test.py 0.25 0.2 0.05 0.03 0 150 1 > Borsuk/agents/dr5/out/rt_5.out 2>&1
bash .scratch/memcap.sh 290 900 uv run --no-project --with numpy python Borsuk/agents/dr5/rule_test.py 0.2 0.25 0 0.04 0 150 1 > Borsuk/agents/dr5/out/rt_6.out 2>&1
bash .scratch/memcap.sh 290 900 uv run --no-project --with numpy python Borsuk/agents/dr5/rule_test.py 0.3 0.3 0 0 0 150 1 > Borsuk/agents/dr5/out/rt_7.out 2>&1
