import json,sys,subprocess
from pathlib import Path
batches=json.loads(Path(__file__).with_name("batches.json").read_text())
pairs=batches[sys.argv[1]]
names=sorted({x for pair in pairs for x in pair.split("__")})
subprocess.run(["python3","-Bu","rice17/prepare.py",*names],check=True)
failed=[]
for pair in pairs:
    a,b=pair.split("__")
    res=subprocess.run(["python3","-Bu","rice17/pair.py",a,b])
    if res.returncode:
        failed.append(pair)
        for log in Path("runs",pair,"pairs").glob("*.log"):
            print(log.read_text()[-2400:])
if failed:sys.exit("FAILED PAIRS: "+str(failed))
