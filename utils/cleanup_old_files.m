function removed = cleanup_old_files(root)
%CLEANUP_OLD_FILES  Remove superseded decentralised-design files left over
%   when the update was extracted over an older copy of the project.
%   Copies of all of them are kept in legacy/. Called by main_run_all.
%
%   removed = cleanup_old_files(root)

old = {'phase2/joint_certs.m', 'phase2/local_cert_J.m', 'phase2/local_cert_static.m', ...
       'phase3/coupling_lmi.m', 'phase4/alloc_core.m', 'phase4/alloc_sdp.m', ...
       'phase4/central_cert.m', 'utils/subsystem_certs.m', 'utils/assemble_storage.m', ...
       'utils/rate_lmi_check.m', 'utils/lti_lmi.m'};
removed = {};
for k = 1:numel(old)
    f = fullfile(root, old{k});
    if exist(f, 'file') == 2 && exist(fullfile(root, 'legacy', [name_of(old{k}) '.m']), 'file') == 2
        delete(f);
        removed{end + 1} = old{k}; %#ok<AGROW>
    end
end
if ~isempty(removed)
    fprintf('Update: removed old files (copies are in legacy/): %s\n', strjoin(removed, ', '));
    rehash;
end
end

function n = name_of(p)
[~, n] = fileparts(p);
end
