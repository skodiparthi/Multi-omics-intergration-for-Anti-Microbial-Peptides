"""Run a user-configured external command and record its timing/exit status.
No shell interpolation; tool-specific parameters remain the operator's responsibility.
"""
import argparse
import json
import subprocess
import time
from datetime import datetime,timezone
from pathlib import Path

if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('--log-dir',type=Path,required=True); p.add_argument('command',nargs=argparse.REMAINDER); a=p.parse_args()
    cmd=a.command[1:] if a.command[:1]==['--'] else a.command
    if not cmd: p.error('Provide a command after --')
    a.log_dir.mkdir(parents=True,exist_ok=False)
    t=time.perf_counter(); start=datetime.now(timezone.utc).isoformat()
    with (a.log_dir/'stdout.txt').open('w') as out,(a.log_dir/'stderr.txt').open('w') as err:
        result=subprocess.run(cmd,stdout=out,stderr=err,check=False)
    (a.log_dir/'execution.json').write_text(json.dumps({'command':cmd,'started_utc':start,'finished_utc':datetime.now(timezone.utc).isoformat(),'elapsed_seconds':time.perf_counter()-t,'exit_code':result.returncode},indent=2)+'\n')
    raise SystemExit(result.returncode)
