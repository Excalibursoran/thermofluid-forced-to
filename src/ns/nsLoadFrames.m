function [R, meta] = nsLoadFrames(label, set, factor)
% nsLoadFrames  The stored design sequences the S-line gate replays.
%
%   R = nsLoadFrames('I1')              % D-off (full-order run), 96x48
%   R = nsLoadFrames('I1', 'on')        % D-on (H skipping run, 600 frames)
%   R = nsLoadFrames('I1', 'off', 2)    % injected 2x2 onto 192x96
%
%   R  NEL x nF double, column f = PHYSICAL density of frame f (filter,
%      projection and passive overwrite already applied when it was stored, as
%      float32 -- results/nn/<label>_rho.f32 and <label>_on_rho.f32, written by
%      n1_dataset / n1b_onpolicy).  Element order is the project's: column-major
%      over (nely x nelx), row 1 = top.
%   factor  each element becomes factor x factor elements.  Same geometry, so
%      the passive block and buffers land exactly on the finer mesh's (which
%      crispReanalysis asserts for 2x2); 1.5 would not be exact and is refused.
%
%   meta.sha256 is the hash of the file read, so a replay records its input.
if nargin < 2 || isempty(set); set = 'off'; end
if nargin < 3 || isempty(factor); factor = 1; end
assert(factor == round(factor) && factor >= 1, 'nsLoadFrames:factor', '只允许整数倍注入');
nelx = 96;  nely = 48;  NEL = nelx*nely;
switch set
    case 'off'; f = fullfile('results','nn',[label '_rho.f32']);
    case 'on';  f = fullfile('results','nn',[label '_on_rho.f32']);
    otherwise;  error('nsLoadFrames:set', '未知数据集 %s', set);
end
fid = fopen(f, 'r');  assert(fid > 0, 'nsLoadFrames:file', '找不到 %s', f);
v = fread(fid, 'single=>double');  fclose(fid);
assert(mod(numel(v), NEL) == 0, 'nsLoadFrames:size', '%s 的长度不是 %d 的整数倍', f, NEL);
R = reshape(v, NEL, []);
if factor > 1
    nF = size(R,2);  Rf = zeros(NEL*factor^2, nF);
    for k = 1:nF
        Rf(:,k) = reshape(kron(reshape(R(:,k), nely, nelx), ones(factor)), [], 1);
    end
    R = Rf;
end
meta = struct('file', f, 'sha256', fileSha256(f), 'nFrames', size(R,2), 'factor', factor);
end
