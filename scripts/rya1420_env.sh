# RYA-1420: environment shared by the G6 Mac drivers (source it; sets REPO, PY, VPY and the Bride env).
REPO=${REPO:-${0:A:h:h}}
cd $REPO; set -a; source config/hosts/mac.env; set +a
export PYTHONPATH=$REPO:$HOME/bride_rya1118 OMP_NUM_THREADS=1 CODEX_BRIDE_MALI_CAP_PLUGIN=$HOME/codex/bride_inputs/rya1282/mali-cap-plugin-v2
PY=$HOME/bride_rya1118/.venv/bin/python; VPY=$HOME/codex/venv/bin/python
