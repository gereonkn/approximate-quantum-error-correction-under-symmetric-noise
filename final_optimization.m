%% ====== PRELOAD DOWN–PROJECTION DATA FOR FIRST CONSTRAINTS ======
% We assume that for each isometry folder m=1,...,12 there are two subfolders:
%    partial_trace_1constraint_right and partial_trace_1constraint_left.
% In each subfolder there are 12 files: partial_trace_irrep1.mat, ..., partial_trace_irrep12.mat.
% Each file contains a variable D (a d_n-by-d_n cell array of sparse matrices).

numIsoFolders = 12;
numIrreps = 12;
% Dimensions for the 12 irreps:
dims = [74, 26, 30, 46, 74, 94, 120, 120, 56, 56, 168, 168];

% Preallocate master cell arrays to hold the down-projection data.
D_right_all = cell(numIsoFolders, 1);
D_left_all  = cell(numIsoFolders, 1);

for m = 1:numIsoFolders
    D_right_all{m} = cell(numIrreps, 1);
    D_left_all{m}  = cell(numIrreps, 1);
    for n = 1:numIrreps
        % Build file name for the right–side data.
        fileRight = fullfile( sprintf('projected_by_first_constraint_isometry_%d', m), ...
                                'partial_trace_1constraint_right', ...
                                sprintf('partial_trace_irrep%d.mat', n) );
        dataR = load(fileRight);  % Expect variable 'D'
        D_right_all{m}{n} = dataR.D;  % D is a d_n-by-d_n cell array
        
        % Build file name for the left–side data.
        fileLeft = fullfile( sprintf('projected_by_first_constraint_isometry_%d', m), ...
                               'partial_trace_1constraint_left', ...
                               sprintf('partial_trace_irrep%d.mat', n) );
        dataL = load(fileLeft);   % Expect variable 'D'
        D_left_all{m}{n} = dataL.D;
    end
end

% Determine the output block dimension (m_out) from the first nonempty block.
m_out = [];
for m_temp = 1:numIsoFolders
    for n_temp = 1:numIrreps
        d_temp = dims(n_temp);
        for i_temp = 1:d_temp
            for j_temp = 1:d_temp
                if ~isempty(D_right_all{m_temp}{n_temp}{i_temp, j_temp})
                    [m_out, m_out2] = size(D_right_all{m_temp}{n_temp}{i_temp, j_temp});
                    if m_out ~= m_out2
                        error('Down-projection block is not square.');
                    end
                    break;
                end
            end
            if ~isempty(m_out), break; end
        end
        if ~isempty(m_out), break; end
    end
    if ~isempty(m_out), break; end
end
if isempty(m_out)
    error('No nonempty down-projection block found.');
end

%% ====== PRECOMPUTE NONZERO INDICES ======
% For each isometry folder m and for each irrep n, precompute the list of (i,j)
% indices for which D_right_all{m}{n}{i,j} and D_left_all{m}{n}{i,j} are nonzero.
nonzeroIndices_right = cell(numIsoFolders, numIrreps);
nonzeroIndices_left  = cell(numIsoFolders, numIrreps);

for m = 1:numIsoFolders
    for n = 1:numIrreps
        d = dims(n);
        nzR = [];  % will hold rows of [i, j] for right–side
        nzL = [];  % for left–side
        for i = 1:d
            for j = 1:d
                % Check the right–side block.
                if ~isempty(D_right_all{m}{n}{i,j}) && nnz(D_right_all{m}{n}{i,j}) > 0
                    nzR = [nzR; i, j]; %#ok<AGROW>
                end
                % Check the left–side block.
                if ~isempty(D_left_all{m}{n}{i,j}) && nnz(D_left_all{m}{n}{i,j}) > 0
                    nzL = [nzL; i, j]; %#ok<AGROW>
                end
            end
        end
        nonzeroIndices_right{m, n} = nzR;
        nonzeroIndices_left{m, n} = nzL;
    end
end

%% ====== CVX MODEL ======
% We now build the CVX model. There are 12 CVX matrix variables X1,...,X12 (with dimensions as in dims).
% For each isometry folder m (m = 1,...,12) we form
%
%   Y_right^(m) = sum_{n=1}^{12} sum_{(i,j) in nonzeroIndices_right{m,n}} X^(n)(i,j)*D_right_all{m}{n}{i,j}
%   Y_left^(m)  = sum_{n=1}^{12} sum_{(i,j) in nonzeroIndices_left{m,n}} X^(n)(i,j)*D_left_all{m}{n}{i,j}
%
% and impose Y_left^(m) == Y_right^(m).

cvx_begin sdp
    % ---- Declare CVX variables for each irrep ----
    variable X1(74,74) hermitian semidefinite
    variable X2(26,26) hermitian semidefinite
    variable X3(30,30) hermitian semidefinite
    variable X4(46,46) hermitian semidefinite
    variable X5(74,74) hermitian semidefinite
    variable X6(94,94) hermitian semidefinite
    variable X7(120,120) hermitian semidefinite
    variable X8(120,120) hermitian semidefinite
    variable X9(56,56) hermitian semidefinite
    variable X10(56,56) hermitian semidefinite
    variable X11(168,168) hermitian semidefinite
    variable X12(168,168) hermitian semidefinite

    % ---- Normalization constraint ----
    trace(X1) + trace(X2) + trace(X3) + trace(X4) + trace(X5) + trace(X6) + ...
    trace(X7) + trace(X8) + trace(X9) + trace(X10) + trace(X11) + trace(X12) == 1;

    % Collect the CVX variables in a cell array for looping.
    Xvars = {X1, X2, X3, X4, X5, X6, X7, X8, X9, X10, X11, X12};

    % ---- For each isometry folder m, build the double sums and impose equality ----
    for m = 1:numIsoFolders
        Y_right = sparse(m_out, m_out);  % initialize the right sum
        Y_left  = sparse(m_out, m_out);   % initialize the left sum

        % Loop over irreps n = 1,...,12.
        for n = 1:numIrreps
            % For right–side: only loop over indices where D_right_all is nonzero.
            nzR = nonzeroIndices_right{m, n};
            for k = 1:size(nzR, 1)
                i = nzR(k,1); j = nzR(k,2);
                Y_right = Y_right + Xvars{n}(i,j) * D_right_all{m}{n}{i,j};
            end
            % For left–side: only loop over indices where D_left_all is nonzero.
            nzL = nonzeroIndices_left{m, n};
            for k = 1:size(nzL, 1)
                i = nzL(k,1); j = nzL(k,2);
                Y_left = Y_left + Xvars{n}(i,j) * D_left_all{m}{n}{i,j};
            end
        end

        % Impose the equality constraint for isometry folder m.
        Y_left == Y_right;
    end

    % ---- Example objective (modify as needed) ----
    minimize( trace(X1) )
cvx_end
