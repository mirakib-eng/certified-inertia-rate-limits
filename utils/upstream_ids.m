function ids = upstream_ids(R, k)
%UPSTREAM_IDS  Run IDs of phases 0..k-1 (which earlier results phase k used).

ids = cell(1, k);
for j = 0:k-1
    ids{j+1} = R.(sprintf('phase%d', j)).meta.runId;
end
end
