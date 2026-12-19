function st = upstream_status(R, k)
%UPSTREAM_STATUS  Gate status (PASS / FAIL / NOT_EVALUATED) of phases 0..k-1.

st = cell(1, k);
for j = 0:k-1
    st{j+1} = R.(sprintf('phase%d', j)).gate.status;
end
end
