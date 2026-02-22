%% ======================= FINAL COMBINED SCRIPT =======================
%% Section 0: Setup and Paths

addpath('replab/replab');
addpath(genpath('QETLAB-0.9'));

% Tolerance for zero (entries below 1e-15 are treated as zero)
tol = 1e-15;
tolchar = 1e-10;




%% Section 4: Load Down–Projected Data for CVX Optimization
% Load the down–projected (isometry–applied) data from the projected folders.
[D_left_first_proj, D_right_first_proj] = loadDownProjectedDataForConstraint('first_constraint', 12);
[D_left_second_proj, D_right_second_proj] = loadDownProjectedDataForConstraint('second_constraint', 2);

%% Section 5: Noise Channels and Choi Construction
p = 0.15;  % bit-flip probability
bitflip = { sqrt(1-p)*eye(2), sqrt(p)*[0 1; 1 0] };
lambda = 0.3;  % dephasing probability
phasedamping = { [1 0; 0 sqrt(1-lambda)], [0 0; 0 sqrt(lambda)] };
gamma = 0.2;
amplitudedamping = { [1 0; 0 sqrt(1-gamma)], [0 sqrt(gamma); 0 0] };

Choi = makeTripleChoiWithReorderAndTensor(bitflip);
dims_ch = [2,2,2,2,2,2,2,2,2,2,2,2];
perm = [1,2,3,7,8,9,4,5,6,10,12,11];
Choi_swap = PermuteSystems(Choi, perm, dims_ch);
Choi = 1/2*(Choi + Choi_swap);
H = applyDownProjections(Choi);

%% Section 6: CVX Optimization (Simplified using 12 irreps)
numIrreps = 12;
numIsoFolders_first = 12;
numIsoFolders_second = 2;

cvx_precision medium
cvx_solver Mosek
cvx_begin sdp
    % Declare one variable for each of the 12 irreps.
    variable X1(74,74)  hermitian semidefinite
    variable X2(26,26)  hermitian semidefinite
    variable X3(30,30)  hermitian semidefinite
    variable X4(46,46)  hermitian semidefinite
    variable X5(74,74)  hermitian semidefinite
    variable X6(94,94)  hermitian semidefinite
    variable X7(120,120) hermitian semidefinite
    variable X8(120,120) hermitian semidefinite
    variable X9(56,56)  hermitian semidefinite
    variable X10(56,56) hermitian semidefinite
    variable X11(168,168) hermitian semidefinite
    variable X12(168,168) complex

    % Normalization:
    trace(X1)+trace(X2)+trace(X3)+trace(X4)+trace(X5)+trace(X6)+...
    trace(X7)+trace(X8)+trace(X9)+trace(X10)+trace(X11)+trace(X12) == 1;
    
    Xvars = {X1, X2, X3, X4, X5, X6, X7, X8, X9, X10, X11, X12};
    
    % First Constraint: For each isometry folder (m = 1,...,12)
    for m = 1:numIsoFolders_first
         Y_left = 0;
         Y_right = 0;
         for n = 1:numIrreps
              Y_left = Y_left + sumDcells(D_left_first_proj{m}{n}, Xvars{n});
              Y_right = Y_right + sumDcells(D_right_first_proj{m}{n}, Xvars{n});
         end
         Y_left == Y_right;
    end
    
    % Second Constraint: For isometry folders (m = 1,2)
    for m = 1:numIsoFolders_second
         Y_left_sec = 0;
         Y_right_sec = 0;
         for n = 1:numIrreps
              Y_left_sec = Y_left_sec + sumDcells(D_left_second_proj{m}{n}, Xvars{n});
              Y_right_sec = Y_right_sec + sumDcells(D_right_second_proj{m}{n}, Xvars{n});
         end
         Y_left_sec == Y_right_sec;
    end
    
    % Objective: maximize a scaled sum of traces.
    Objective = 0;
    for n = 1:numIrreps
         Objective = Objective + trace(Xvars{n} * H{n});
    end
    maximize(64 * real(Objective));
cvx_end

disp('CVX optimization completed successfully.');

%% (Optional) Combine the 12 X matrices into a block-diagonal matrix.
X_large = combine_small_matrices(Xvars);
[err1, err2] = checkConstraints(X_large);
fprintf('Frobenius norm differences: %e, %e\n', err1, err2);



function [D_left_proj, D_right_proj] = loadDownProjectedDataForConstraint(constraintTag, numIsoFolders)
    % loadDownProjectedDataForConstraint loads down-projected data from isometry folders.
    %
    % [D_left_proj, D_right_proj] = loadDownProjectedDataForConstraint(constraintTag, numIsoFolders)
    %
    % Inputs:
    %   constraintTag  - 'first_constraint' or 'second_constraint'
    %   numIsoFolders  - number of isometry folders to process
    %
    % Outputs:
    %   D_left_proj and D_right_proj are cell arrays containing the down-projected
    %   data for irrep 1 (used as a representative) from the 'left' and 'right'
    %   subfolders.
    D_left_proj = cell(numIsoFolders,1);
    D_right_proj = cell(numIsoFolders,1);
    
    for m = 1:numIsoFolders
        switch lower(constraintTag)
            case 'first_constraint'
                baseFolder = sprintf('projected_by_first_constraint_isometry_%d', m);
                leftSubfolder = 'partial_trace_1constraint_left';
                rightSubfolder = 'partial_trace_1constraint_right';
            case 'second_constraint'
                baseFolder = sprintf('projected_by_secondConstraint_isometry_%d', m);
                leftSubfolder = 'partial_trace_2constraint_left';
                rightSubfolder = 'partial_trace_2constraint_right';
            otherwise
                error('Unknown constraint tag: %s', constraintTag);
        end
        
        leftFile = fullfile(baseFolder, leftSubfolder, 'partial_trace_irrep1.mat');
        rightFile = fullfile(baseFolder, rightSubfolder, 'partial_trace_irrep1.mat');
        
        if exist(leftFile, 'file')
            S = load(leftFile, 'D');
            D_left_proj{m}{1} = S.D;
        else
            D_left_proj{m}{1} = [];
        end
        
        if exist(rightFile, 'file')
            S = load(rightFile, 'D');
            D_right_proj{m}{1} = S.D;
        else
            D_right_proj{m}{1} = [];
        end
    end
end



function Y = sumDcells(Dcells, X)
    % Returns Y = sum_{i,j} X(i,j)*Dcells{i,j}.
    [rows, cols] = size(Dcells);
    Y = 0;
    for i = 1:rows
        for j = 1:cols
            Y = Y + X(i,j) * Dcells{i,j};
        end
    end
end

function X_large = combine_small_matrices(Xvars)
    % Combines a cell array of matrices into a block-diagonal matrix.
    X_large = blkdiag(Xvars{:});
end



function S = swap(local_dimension)
    % Constructs the swap operator for a given local dimension using sparse operations.
    d2 = local_dimension^2;
    S = sparse(d2, d2);
    for ii = 1:local_dimension
        for jj = 1:local_dimension
            E1 = sparse(local_dimension, local_dimension);
            E2 = sparse(local_dimension, local_dimension);
            E1(ii,jj) = 1;
            E2(jj,ii) = 1;
            S = S + kron(E1, E2);
        end
    end
end

function U = random_unitary_2x2()
    % Generates a random 2x2 unitary matrix.
    A = randn(2) + 1i*randn(2);
    [Q, R] = qr(A);
    d = diag(R);
    lambda = d./abs(d);
    U = Q*diag(lambda);
end


function H = applyDownProjections(X_large)
    % Applies down-projections to X_large using a repset stored in a file.
    H = cell(12,1);
    for n = 1:12
        matFile = fullfile('repset_data', sprintf('basis%dl.mat', n));
        if ~exist(matFile, 'file')
            error('File %s not found.', matFile);
        end
        dataStruct = load(matFile);
        varName = sprintf('basis%dl', n);
        if ~isfield(dataStruct, varName)
            error('Variable "%s" not found in file %s.', varName, matFile);
        end
        basis = dataStruct.(varName);
        H{n} = basis' * X_large * basis;
    end
end

function bigOp = makeTripleChoiWithReorderAndTensor(krausOps)
    % Builds the triple-tensor Choi matrix for a single-qubit channel,
    % reorders the factors, and tensors with additional identities.
    choiSingle = buildSingleQubitChoi(krausOps);
    choiTriple_naive = kron(kron(choiSingle, choiSingle), choiSingle);
    reorderChoi = PermuteSystems(choiTriple_naive, [1 3 5 2 4 6], [2 2 2 2 2 2]);
    Id3 = speye(8);
    Id1 = speye(2);
    phi = 1/sqrt(2)*[1;0;0;1];
    phiProj = phi*phi';
    bigOp = kron(kron(kron(reorderChoi, Id3), phiProj), Id1);
end

function choiMat = buildSingleQubitChoi(krausOps)
    % Constructs the 4x4 Choi matrix for a single-qubit channel from its Kraus ops.
    d = 2;
    ketOmega = zeros(d*d,1);
    for k = 1:d
        idx = (k-1)*d + k;
        ketOmega(idx) = 1;
    end
    OmegaProj = ketOmega * ketOmega';
    scalefac = 1/d;
    choiMat = sparse(4,4);
    for a = 1:numel(krausOps)
        Ka = krausOps{a};
        Ka_tens_I = kron(Ka, eye(d));
        choiMat = choiMat + Ka_tens_I * OmegaProj * Ka_tens_I';
    end
    choiMat = scalefac * choiMat;
end
