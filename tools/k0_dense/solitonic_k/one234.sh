echo 600 > /proc/self/oom_score_adj
mkdir claims/$2_$6 2>/dev/null || exit 0
export WMIN=.57; exec /home/user/w/v/bin/python st.py "$@"
