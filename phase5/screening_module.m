function [cApp, st] = screening_module(st, cmd, tNow, lim) %#codegen
%SCREENING_MODULE  Trusted screening module, Algorithm 1 (Section 8.8).
%   Runs at every control interrupt; code-generation friendly (no
%   dynamic memory), so it can also run inside a Simulink MATLAB Function.
%
%   [cApp, st] = screening_module(st, cmd, tNow, lim)
%
%   st    state: .cApp (applied J) .cTgt (target) .tLast .lastSeq .fault
%                .nAcc .nRej (counters)
%         start with st = screening_init(J0, t0)
%   cmd   .valid (a command arrived this interrupt) .J .seq .timestamp .macOK
%   tNow  time of the module's own trusted monotonic clock [s]
%   lim   .Jmin .Jmax (certified box)  .gamma (budget)  .tauMax (staleness)
%
%   ALGORITHM 1
%   1. A command is accepted only if its MAC is valid, its sequence number
%      is new (seq > lastSeq: no replay, no reordering) and it is fresh
%      (0 <= tNow - timestamp <= tauMax). Accepted: target = cmd.J projected
%      onto [Jmin, Jmax]. Rejected: discarded and counted.
%   2. dt = tNow - tLast is MEASURED (not the nominal Tc), and the applied
%      value moves toward the target by at most gamma*dt.
%   3. On an internal fault the applied value is held (dJ/dt = 0 is admissible).
%   Lemma 1: the applied J always stays in the box and |dJ| <= gamma*dt.

if cmd.valid
    age = tNow - cmd.timestamp;
    if cmd.macOK && cmd.seq > st.lastSeq && age >= 0 && age <= lim.tauMax
        st.cTgt    = min(max(cmd.J, lim.Jmin), lim.Jmax);
        st.lastSeq = cmd.seq;
        st.nAcc    = st.nAcc + 1;
    else
        st.nRej    = st.nRej + 1;
    end
end
dt = max(tNow - st.tLast, 0);
if ~st.fault
    d    = st.cTgt - st.cApp;
    step = lim.gamma * dt;
    if abs(d) <= step
        st.cApp = st.cTgt;
    else
        st.cApp = st.cApp + sign(d) * step;
    end
    st.cApp = min(max(st.cApp, lim.Jmin), lim.Jmax);
end
st.tLast = tNow;
cApp = st.cApp;
end
