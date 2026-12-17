function d = canlab_qc_read_spm_design(SPM)
% Read only the design of an SPM first-level model, without loading the whole SPM.mat file
%
% :Usage:
% ::
%
%     d = canlab_qc_read_spm_design(SPM)
%
% A single-trial SPM.mat can hold several hundred MB, most of which is not
% the design. Files saved in MATLAB's v7.3 format are HDF5 files, so the
% fields needed here are read on their own. Older formats are loaded normally.
%
% ..
%     Author and copyright information:
%
%     Copyright (C) 2026  Michael Sun / CANlab
%
%     This program is free software: you can redistribute it and/or modify
%     it under the terms of the GNU General Public License as published by
%     the Free Software Foundation, either version 3 of the License, or
%     (at your option) any later version.
% ..
%
% :Inputs:
%
%   **SPM:**
%        Path of an SPM.mat file, or an SPM structure.
%
% :Outputs:
%
%   **d:**
%        Structure with fields:
%          - X, Xw: design matrix, and the filtered and whitened design SPM
%            estimates with (SPM.xX.xKXs.X; [] if the model is not estimated)
%          - name, iB, nscan, RT, UNITS
%          - xBF: UNITS, dt, T, T0 and bf (first basis function only), as far as
%            the file has them; used to rebuild responses past the end of the scan
%          - Sess(k): row, col, ntask (number of task columns), U(i) with
%            name, ons, dur; and scan (file name of the run's first volume)
%          - file, datenum: path and modification time of the SPM.mat file
%
% :Examples:
% ::
%
%     B = canlab_qc_sim_dataset(tempname);
%     d = canlab_qc_read_spm_design(B.spm_files{1});
%     figure; imagesc(zscore(d.X)); title(d.file, 'Interpreter', 'none');
%
% :See also:
%   canlab_fmri_qc, canlab_qc_trials, canlab_qc_model

file = '';  dn = NaN;
if isstruct(SPM)
    if isfield(SPM, 'Xw') && isfield(SPM, 'Sess'), d = SPM; return, end     % already a design structure
    if isfield(SPM, 'SPM'), SPM = SPM.SPM; end
else
    file = char(SPM);
    q = dir(file);
    if isempty(q), error('canlab_qc:noSPM', 'File not found: %s', file); end
    dn = q(1).datenum;
    fid = fopen(file, 'r');  h = fread(fid, 20, '*char')';  fclose(fid);
    if startsWith(h, 'MATLAB 7.3')
        SPM = read_hdf5(file);
    else
        S = load(file, 'SPM');  SPM = S.SPM;
    end
end

d = struct('X', full(SPM.xX.X), 'Xw', [], 'name', {cellstr(string(SPM.xX.name(:)))}, 'iB', SPM.xX.iB(:)', 'nscan', SPM.nscan(:)', ...
    'RT', SPM.xY.RT, 'UNITS', SPM.xBF.UNITS, 'xBF', struct(), 'Sess', [], 'file', file, 'datenum', dn);
for f = {'UNITS', 'dt', 'T', 'T0', 'bf'}
    if isfield(SPM.xBF, f{1}), d.xBF.(f{1}) = SPM.xBF.(f{1}); end
end
if isfield(d.xBF, 'bf'), d.xBF.bf = full(d.xBF.bf(:, 1)); end
if isfield(SPM.xX, 'xKXs') && isstruct(SPM.xX.xKXs) && isfield(SPM.xX.xKXs, 'X'), d.Xw = full(SPM.xX.xKXs.X); end

for k = 1:numel(SPM.Sess)
    s = SPM.Sess(k);
    o = struct('row', s.row(:)', 'col', s.col(:)', 'ntask', 0, 'U', [], 'scan', '');
    nC = 0;
    if isfield(s, 'C') && isstruct(s.C) && isfield(s.C, 'C'), nC = size(s.C.C, 2); end
    o.ntask = numel(o.col) - nC;
    U = struct('name', {}, 'ons', {}, 'dur', {});
    for i = 1:numel(s.U)
        n = s.U(i).name;  if iscell(n), n = n{1}; end
        U(i) = struct('name', strtrim(char(n)), 'ons', s.U(i).ons(:), 'dur', s.U(i).dur(:));
    end
    o.U = U;
    if isfield(SPM.xY, 'P') && ~isempty(SPM.xY.P)
        P = SPM.xY.P;  if iscell(P), P = char(P); end
        if size(P, 1) >= o.row(1), o.scan = regexprep(strtrim(P(o.row(1), :)), ',\d+$', ''); end
    end
    if k == 1, d.Sess = o; else, d.Sess(k) = o; end
end
end


% -------------------------------------------------------------------------
% HDF5 (v7.3) reader for named fields only
% -------------------------------------------------------------------------
function SPM = read_hdf5(file)
spec.xX = struct('X', [], 'name', [], 'iB', [], 'xKXs', struct('X', []));
spec.Sess = struct('row', [], 'col', [], 'U', struct('name', [], 'ons', [], 'dur', []), 'C', struct('C', []));
spec.xY = struct('P', [], 'RT', []);
spec.xBF = struct('UNITS', [], 'dt', [], 'T', [], 'T0', [], 'bf', []);
spec.nscan = [];
fid = H5F.open(file, 'H5F_ACC_RDONLY', 'H5P_DEFAULT');
c = onCleanup(@() H5F.close(fid));
id = H5G.open(fid, '/SPM');
SPM = read_struct(fid, id, spec);
H5G.close(id);
end

function S = read_struct(fid, gid, spec)
% Structure (array) stored as group gid, with only the fields named in spec.
% A 1 x 1 structure holds its fields directly; an array holds one object reference per element.
S = struct();
for f = fieldnames(spec)'
    nm = f{1};
    if ~H5L.exists(gid, nm, 'H5P_DEFAULT'), continue, end
    id = H5O.open(gid, nm, 'H5P_DEFAULT');
    if is_refs(id) && ~strcmp(attr(id, 'MATLAB_class'), 'cell')
        r = H5D.read(id);
        for i = 1:size(r(:, :), 2)
            e = H5R.dereference(fid, 'H5R_OBJECT', r(:, i));
            S(i).(nm) = read_any(fid, e, spec.(nm));
            H5O.close(e);
        end
    else
        S(1).(nm) = read_any(fid, id, spec.(nm));
    end
    H5O.close(id);
end
end

function x = read_any(fid, id, spec)
if H5I.get_type(id) == H5ML.get_constant_value('H5I_GROUP')
    if isempty(spec), x = []; else, x = read_struct(fid, id, spec); end
    return
end
if ~isempty(attr(id, 'MATLAB_empty')), x = [];  return, end
x = H5D.read(id);
cls = attr(id, 'MATLAB_class');
if is_refs(id)
    r = x;  x = cell(1, size(r(:, :), 2));
    for i = 1:numel(x)
        e = H5R.dereference(fid, 'H5R_OBJECT', r(:, i));
        x{i} = read_any(fid, e, []);
        H5O.close(e);
    end
elseif strcmp(cls, 'char')
    x = char(x);
end
end

function tf = is_refs(id)
tf = false;
if H5I.get_type(id) ~= H5ML.get_constant_value('H5I_DATASET'), return, end
t = H5D.get_type(id);
tf = H5T.get_class(t) == H5ML.get_constant_value('H5T_REFERENCE');
H5T.close(t);
end

function v = attr(id, name)
v = [];
try
    a = H5A.open(id, name, 'H5P_DEFAULT');
catch
    return
end
v = H5A.read(a);  H5A.close(a);
if ischar(v), v = strtrim(v(:)'); end
end
