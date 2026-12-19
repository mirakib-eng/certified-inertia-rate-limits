function R = run_review_emt()
%RUN_REVIEW_EMT  Review S12: legitimate switching-EMT run to complete
%   settling (10 s instead of 4 s). Saves emt_switching_settle.mat and
%   fig_emt_sw_*_settle; the earlier results are not overwritten.
R = emt_switching('2inv', struct('runs', 3, 'Tlegit', 10, 'tag', '_settle'));
end
