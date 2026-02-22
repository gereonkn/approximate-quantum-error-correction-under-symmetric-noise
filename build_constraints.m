


% Tolerance for zero (entries below 1e-15 are treated as zero)
tol = 1e-15;
tolchar = 1e-10;



%% Section 2: Partial–Trace Transformations (Simplified)
transformationFuncs{1} = @(X) PartialTrace(X, 2, [512,2,4]);
transformationFuncs{2} = @(X) kron(speye(8)/8, PartialTrace(X, [1,3], [8,64,2,4]));
transformationFuncs{3} = @(X) PartialTrace(X, [1,3,4], [8,8,8,2,2,2]);
transformationFuncs{4} = @(X) kron(PartialTrace(X, [1,3,4,6], [8,8,8,2,2,2]), speye(2)/2);

outputFolders = { 'partial_trace_1constraint_left', ...
                  'partial_trace_1constraint_right', ...
                  'partial_trace_2constraint_left', ...
                  'partial_trace_2constraint_right' };
for k = 1:numel(outputFolders)
    if ~exist(outputFolders{k}, 'dir')
        mkdir(outputFolders{k});
    end
end

for irrepN = 1:12
    inFile = fullfile('psi1_basis', sprintf('psi1_irrep%d.mat', irrepN));
    dataStruct = load(inFile);
    fn = fieldnames(dataStruct);
    basisCells = dataStruct.(fn{1});
    [dRows, ~] = size(basisCells);
    for alpha = 1:4
        D = cell(dRows, dRows);
        for i = 1:dRows
            for j = 1:dRows
                blockX = basisCells{i,j};
                % Apply the transformation unconditionally.
                D{i,j} = transformationFuncs{alpha}(blockX);
            end
        end
        outFile = fullfile(outputFolders{alpha}, sprintf('partial_trace_irrep%d.mat', irrepN));
        save(outFile, 'D', '-v7.3');
    end
    fprintf('Partial–trace done for Irrep %d.\n', irrepN);
end

%% Section 3: APPLY ISOMETRIES
% Build the first and second constraint isometries.
firstConstraintIsometries = buildFirstConstraintIsometries();
secondConstraintIsometries = buildSecondConstraintIsometries();

% Process the partial–trace files with the isometries.
processIsometryFiles(firstConstraintIsometries, 'partial_trace_1constraint');
processIsometryFiles(secondConstraintIsometries, 'partial_trace_2constraint');


function firstConstraintIsometries = buildFirstConstraintIsometries()
    % Builds and returns the first-constraint isometry set.
    x1 = kron(speye(8), kron(swap(2), kron(speye(2), kron(swap(2), speye(2)))));
    x2 = kron(speye(8), kron(speye(2), kron(swap(2), kron(speye(2), swap(2)))));
    x3 = kron(speye(8), swap(8));
    G22_fc = replab.PermutationGroup.of([2 1 3 5 4 6], [1 3 2 4 6 5], [4 5 6 1 2 3]);
    disp(['Order of G22 (first constraint): ', num2str(G22_fc.order)]);
    PRep_fc = repByImages(G22_fc, 'C', 2^9, ...
                'preimages', {[2 1 3 5 4 6], [1 3 2 4 6 5], [4 5 6 1 2 3]}, ...
                'images', {x1, x2, x3});
    PDec_fc = PRep_fc.decomposition;
    
    basis1_fc = sparse(PDec_fc.component(1).basis());
    basis2_fc = sparse(PDec_fc.component(2).basis());
    basis3_fc = sparse(PDec_fc.component(3).basis());
    basis4_fc = sparse(PDec_fc.component(4).basis());
    
    repset5_fc = sparse(2^9, PDec_fc.component(5).multiplicity());
    for i = 1:72
         repset5_fc(:, i) = sparse(PDec_fc.component(5).irrep(i).basis(1));
    end
    repset6_fc = sparse(2^9, PDec_fc.component(6).multiplicity());
    for i = 1:88
         repset6_fc(:, i) = sparse(PDec_fc.component(6).irrep(i).basis(1));
    end
    
    ket00 = sparse([1;0;0;0]);
    ket01 = sparse([0;1;0;0]);
    ket10 = sparse([0;0;1;0]);
    ket11 = sparse([0;0;0;1]);
    v1_ = ket00;
    v2_ = (ket01+ket10)/sqrt(2);
    v3_ = ket11;
    v4_ = (ket10-ket01)/sqrt(2);
    
    rep1l = sparse(kron(basis1_fc, v1_));
    rep2l = sparse(kron(basis2_fc, v1_));
    rep3l = sparse(kron(basis3_fc, v1_));
    rep4l = sparse(kron(basis4_fc, v1_));
    rep5l = sparse(kron(repset5_fc, v1_));
    rep6l = sparse(kron(repset6_fc, v1_));
    rep7l = sparse(kron(basis1_fc, v4_));
    rep8l = sparse(kron(basis2_fc, v4_));
    rep9l = sparse(kron(basis3_fc, v4_));
    rep10l = sparse(kron(basis4_fc, v4_));
    rep11l = sparse(kron(repset5_fc, v4_));
    rep12l = sparse(kron(repset6_fc, v4_));
    
    firstConstraintIsometries = {rep1l, rep2l, rep3l, rep4l, rep5l, rep6l, ...
                                 rep7l, rep8l, rep9l, rep10l, rep11l, rep12l};
end

function secondConstraintIsometries = buildSecondConstraintIsometries()
    % Builds and returns the second-constraint isometry set.
    x1_sec = kron(swap(2), speye(2));
    x2_sec = kron(speye(2), swap(2));
    G22_sec = replab.PermutationGroup.of([2 1 3], [1 3 2]);
    disp(['Order of G22 (sec): ', num2str(G22_sec.order)]);
    PRep_sec = repByImages(G22_sec, 'C', 2^3, 'preimages', {[2 1 3], [1 3 2]}, 'images', {x1_sec, x2_sec});
    PDec_sec = PRep_sec.decomposition;
    basis1_sec = sparse(PDec_sec.component(1).basis());
    basis2_sec = sparse(PDec_sec.component(2).basis());
    
    repset_basis2_sec = sparse(8,2);
    for i = 1:2
        repset_basis2_sec(:, i) = PDec_sec.component(2).irrep(i).basis(1);
    end
    
    rep1l_second_const = sparse(32, 2*size(basis1_sec,2));
    k = 0;
    for i = 1:size(basis1_sec,2)
        rep1l_second_const(:, k+1) = kron(basis1_sec(:, i), kron([1;0], [1;0]));
        rep1l_second_const(:, k+2) = kron(basis1_sec(:, i), kron([1;0], [0;1]));
        k = k + 2;
    end
    
    rep2l_second_const = sparse(32, 2*size(repset_basis2_sec,2));
    k = 0;
    for i = 1:size(repset_basis2_sec,2)
        rep2l_second_const(:, k+1) = kron(repset_basis2_sec(:, i), kron([1;0], [1;0]));
        rep2l_second_const(:, k+2) = kron(repset_basis2_sec(:, i), kron([1;0], [0;1]));
        k = k + 2;
    end
    
    secondConstraintIsometries = {rep1l_second_const, rep2l_second_const};
end

function processIsometryFiles(isometries, partialTracePrefix)
    % processIsometryFiles applies each isometry in the given cell array to
    % the partial–trace files stored in folders with names beginning with partialTracePrefix.
    %
    % The function processes both the 'left' and 'right' subfolders.
    numIsoFolders = length(isometries);
    sides = {'left', 'right'};
    
    for m = 1:numIsoFolders
        isoFolder = sprintf('projected_by_%s_isometry_%d', partialTracePrefix, m);
        if ~exist(isoFolder, 'dir')
            mkdir(isoFolder);
        end
        V = isometries{m};
        for s = 1:length(sides)
            folderName = sprintf('%s_%s', partialTracePrefix, sides{s});
            outSubfolder = fullfile(isoFolder, folderName);
            if ~exist(outSubfolder, 'dir')
                mkdir(outSubfolder);
            end
            filesList = dir(fullfile(folderName, 'partial_trace_irrep*.mat'));
            for fidx = 1:length(filesList)
                inFile = fullfile(folderName, filesList(fidx).name);
                dStruct = load(inFile);
                fn = fieldnames(dStruct);
                if isempty(fn), continue; end
                Dcell = dStruct.(fn{1});
                Dproj = cellfun(@(B) processBlock(B, V), Dcell, 'UniformOutput', false);
                outFile = fullfile(outSubfolder, filesList(fidx).name);
                S = struct('D', Dproj);
                if exist(outFile, 'file')
                    save(outFile, '-append', '-struct', 'S');
                else
                    save(outFile, '-struct', 'S', '-v7.3');
                end
            end
        end
    end
end

function out = processBlock(B, V)
    % processBlock returns V' * B * V if B is nonempty; otherwise returns [].
    if isempty(B)
         out = [];
    else
         out = V' * B * V;
    end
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