function DB = r3Database(ids, dataDir)
% r3Database  The design database the R3 starts and models are built from:
% the CONVERGED C0 optima of the given training points (registered: points that
% did not converge do not enter the training set).
%
%   DB = r3Database()                       % all 64 training points
%   DB = r3Database({'T001',...,'T016'})    % a learning-curve subset
%
%   DB.ids, DB.P [N x 3] = [v beta k], DB.Pn (r3Norm), DB.k, DB.X [NEL x N]
%   (final design variables x*), DB.J, DB.excluded (ids dropped as unconverged)
if nargin < 2 || isempty(dataDir); dataDir = fullfile('results','r3','data'); end
if nargin < 1 || isempty(ids)
    S = r3Samples();  ids = {S(strcmp({S.set},'train')).id};
end
DB = struct('ids',{{}},'P',zeros(0,3),'X',[],'J',[],'excluded',{{}});
for i = 1:numel(ids)
    L = load(fullfile(dataDir, [ids{i} '_C0.mat']));  r = L.rec;
    if ~r.converged; DB.excluded{end+1} = ids{i}; continue; end
    DB.ids{end+1} = ids{i};
    DB.P(end+1,:) = [r.p.v, r.p.beta, r.p.k];
    DB.X(:, end+1) = r.x(:);
    DB.J(end+1) = r.final.J;
end
DB.Pn = r3Norm(DB.P);
DB.k = DB.P(:,3);
end
