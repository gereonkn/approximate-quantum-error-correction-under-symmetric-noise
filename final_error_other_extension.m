%% ======================= FINAL COMBINED SCRIPT =======================
%% Section 0: Setup and Paths

addpath('replab/replab');
addpath(genpath('QETLAB-0.9'));

% Tolerance for zero (entries below 1e-15 are treated as zero)
tol = 1e-15;
tolchar = 1e-10;
%% Section 0.5: Save "repset" Data Separately
% Create folder for saving small-space "repset" data.
if ~exist('repset_data','dir')
    mkdir('repset_data');
end
%{
%% Section 1: BASIS CONSTRUCTION FOR 12 IRREPS
% Compute the irreducible decomposition using Replab/QETLAB
x1 = kron(swap(2), kron(speye(2), kron(swap(2), kron(speye(2), kron(swap(2), speye(2))))));
x2 = kron(speye(2), kron(swap(2), kron(speye(2), kron(swap(2), kron(speye(2), swap(2))))));
x3 = kron(speye(8), swap(8));


G22 = replab.PermutationGroup.of([2 1 3 5 4 6 8 7 9], [1 3 2 4 6 5 7 9 8], [1 2 3 7 8 9 4 5 6]);
disp(['Order of G22: ', num2str(G22.order)]);
PRep = repByImages(G22, 'C', 2^9, ...
         'preimages', {[2 1 3 5 4 6 8 7 9], [1 3 2 4 6 5 7 9 8], [1 2 3 7 8 9 4 5 6]}, ...
         'images', {x1,x2,x3});
PDec = PRep.decomposition;

% --- Extract small-space bases ---
basis1 = PDec.component(1).basis(); % dimension 74
basis2 = PDec.component(2).basis(); % 26
basis3 = PDec.component(3).basis(); % 30
basis4 = PDec.component(4).basis(); % 46

% For components 5 and 6 (two vectors per irrep)
basis5   = zeros(512,148);
k = 0;
for i = 1:74
    basis5(:,k+1) = PDec.component(5).irrep(i).basis(1);
    basis5(:,k+2) = PDec.component(5).irrep(i).basis(2);
    k = k + 2;
end
k = 0;
basis6   = zeros(512,188);
for i = 1:94
    basis6(:,k+1) = PDec.component(6).irrep(i).basis(1);
    basis6(:,k+2) = PDec.component(6).irrep(i).basis(2);
    k= k+2;
end

%}

%{
%% Section 1: BASIS CONSTRUCTION FOR 12 IRREPS
% Compute the irreducible decomposition using Replab/QETLAB
x1 = kron(swap(2), kron(speye(2), kron(swap(2), kron(speye(2), kron(swap(2), speye(2))))));
x2 = kron(speye(2), kron(swap(2), kron(speye(2), kron(swap(2), kron(speye(2), swap(2))))));
x3 = kron(speye(8), swap(8));

G22 = replab.PermutationGroup.of([2 1 3 5 4 6 8 7 9], [1 3 2 4 6 5 7 9 8], [1 2 3 7 8 9 4 5 6]);
disp(['Order of G22: ', num2str(G22.order)]);
PRep = repByImages(G22, 'C', 2^9, ...
         'preimages', {[2 1 3 5 4 6 8 7 9], [1 3 2 4 6 5 7 9 8], [1 2 3 7 8 9 4 5 6]}, ...
         'images', {x1,x2,x3});

PDec = PRep.decomposition;

% --- Extract small-space bases ---
basis1 = PDec.component(1).basis(); % dimension 74
basis2 = PDec.component(2).basis(); % 26
basis3 = PDec.component(3).basis(); % 30
basis4 = PDec.component(4).basis(); % 46

% For components 5 and 6 (two vectors per irrep)
basis5   = zeros(512,148);
k = 0;
for i = 1:74
    basis5(:,k+1) = PDec.component(5).irrep(i).basis(1);
    basis5(:,k+2) = PDec.component(5).irrep(i).basis(2);
    k = k + 2;
end
k = 0;
basis6   = zeros(512,188);
for i = 1:94
    basis6(:,k+1) = PDec.component(6).irrep(i).basis(1);
    basis6(:,k+2) = PDec.component(6).irrep(i).basis(2);
    k= k+2;
end
%}
%{
% --- Define kets and irreducible vectors ---
ket000 = [1;0;0;0;0;0;0;0];
ket001 = [0;1;0;0;0;0;0;0];
ket010 = [0;0;1;0;0;0;0;0];
ket011 = [0;0;0;1;0;0;0;0];
ket100 = [0;0;0;0;1;0;0;0];
ket101 = [0;0;0;0;0;1;0;0];
ket110 = [0;0;0;0;0;0;1;0];
ket111 = [0;0;0;0;0;0;0;1];

sqrt3 = sqrt(3); sqrt2 = sqrt(2); sqrt6 = sqrt(6);
v1 = ket000;
v2 = (ket001+ket010+ket100)/sqrt3;
v3 = (ket011+ket101+ket110)/sqrt3;
v4 = ket111;
v5 = (ket001+ket010-2*ket100)/sqrt6;
v6 = (ket101+ket110-2*ket011)/sqrt6;
v7 = (ket001-ket010)/sqrt2;
v8 = (ket110-ket101)/sqrt2;
%}
% --- Compute lifted bases for all 12 irreps ---
% Parameters (d, r) for each irrep:
%   Irrep 1: d=74, r=4
%   Irrep 2: d=26, r=4
%   Irrep 3: d=30, r=4
%   Irrep 4: d=46, r=4
%   Irrep 5: d=74, r=8
%   Irrep 6: d=94, r=8
%   Irrep 7: d=120, r=2
%   Irrep 8: d=120, r=2
%   Irrep 9: d=56, r=2
%   Irrep 10: d=56, r=2
%   Irrep 11: d=168, r=4
%   Irrep 12: d=168, r=4

if ~exist('psi1_basis','dir')
    mkdir('psi1_basis');
end


u = random_unitary_2x2();
y1 = kron(eye(8), kron(swap(8),kron(eye(2),swap(2))));
y2 = kron(x1,eye(8));
y3 = kron(x2,eye(8));
y4 = kron(eye(512),kron(u,kron(u,u)));

conj1 = y1;
conj2 = y2;
conj3 = y1*y2;
conj4 = y2*y3;
conj5 = y1*y2*y3;
%}
%{
% --- Irrep 1 --- symmetric subspace U(2) and   conj1.) 4 conj2.) 4 conj3.) 4 conj4.) 4 conj5.) 4
%isomorphism type (S3)[1+] (S2)[1+]
dim1 = 74;
repset1l = zeros(4096,dim1);
basis1l = zeros(4096, 4*dim1);
for i = 1:dim1

    basis1l(:, (4*(i-1)+1)) = kron(basis1(:,i), v1);
    basis1l(:, (4*(i-1)+2)) = kron(basis1(:,i), v2);
    basis1l(:, (4*(i-1)+3)) = kron(basis1(:,i), v3);
    basis1l(:, (4*(i-1)+4)) = kron(basis1(:,i), v4);
    repset1l(:, i) = kron(basis1(:,i), v1);

    %tests
    irrep_basis = [kron(basis1(:,i), v1)';kron(basis1(:,i), v2)';kron(basis1(:,i), v3)';kron(basis1(:,i), v4)']';
    testSubspaceInvariance(irrep_basis, y1, 10e-10)
    testSubspaceInvariance(irrep_basis, y2, 10e-10)
    testSubspaceInvariance(irrep_basis, y3, 10e-10)
    testSubspaceInvariance(irrep_basis, y4, 10e-10)
    val1 = smallBlockCharacter(irrep_basis, conj1);
    val2 = smallBlockCharacter(irrep_basis, conj2);
    val3 = smallBlockCharacter(irrep_basis, conj3);
    val4 = smallBlockCharacter(irrep_basis, conj4);
    val5 = smallBlockCharacter(irrep_basis, conj5);
    if abs(val1-4)>tolchar | abs(val2-4)>tolchar | abs(val3-4)>tolchar | abs(val4-4)>tolchar | abs(val5-4)>tolchar
        error('bad isomorphism irrep 1')
    end    

end

random_matrix = rand(dim1,dim1);
X_large = basis1l*kron(random_matrix,eye(4)/4)*basis1l';
if norm(X_large - y1*X_large*y1') >tolchar | norm(X_large - y2*X_large*y2')>tolchar | norm(X_large - y3*X_large*y3')>1 | norm(X_large - y4*X_large*y4')>tolchar
    error('norm irrep 1')
end


basis1l = sparse(basis1l);
BasisCells_irrep1 = buildBasisCells(basis1l, dim1, 4);
save(fullfile('psi1_basis','psi1_irrep1.mat'), 'BasisCells_irrep1', '-v7.3');



% --- Irrep 2 --- symmetric subspace U(2) and  conj1.) 4 conj2.) -4 conj3.) -4 conj4.) 4 conj5.) 4
%isomorphism type (S3)[1-] (S2)[1+]

dim2 = 26;
repset2l = zeros(4096,dim2);
basis2l = zeros(4096, 4*dim2);
for i = 1:dim2

    basis2l(:, (4*(i-1)+1)) = kron(basis2(:,i), v1);
    basis2l(:, (4*(i-1)+2)) = kron(basis2(:,i), v2);
    basis2l(:, (4*(i-1)+3)) = kron(basis2(:,i), v3);
    basis2l(:, (4*(i-1)+4)) = kron(basis2(:,i), v4);
    repset2l(:,i) = kron(basis2(:,i), v1);

    %tests
    irrep_basis = [kron(basis2(:,i), v1)';kron(basis2(:,i), v2)';kron(basis2(:,i), v3)';kron(basis2(:,i), v4)']';
    testSubspaceInvariance(irrep_basis, y1, 10e-10)
    testSubspaceInvariance(irrep_basis, y2, 10e-10)
    testSubspaceInvariance(irrep_basis, y3, 10e-10)
    testSubspaceInvariance(irrep_basis, y4, 10e-10)
    val1 = smallBlockCharacter(irrep_basis, conj1);
    val2 = smallBlockCharacter(irrep_basis, conj2);
    val3 = smallBlockCharacter(irrep_basis, conj3);
    val4 = smallBlockCharacter(irrep_basis, conj4);
    val5 = smallBlockCharacter(irrep_basis, conj5);
    if abs(val1-4)>tolchar | abs(val2+4)>tolchar | abs(val3+4)>tolchar | abs(val4-4)>tolchar | abs(val5-4)>tolchar
        error('bad isomorphism irrep 2')
    end
end


random_matrix = rand(dim2,dim2);
X_large = basis2l*kron(random_matrix,eye(4)/4)*basis2l';
if norm(X_large - y1*X_large*y1') >tolchar | norm(X_large - y2*X_large*y2')>tolchar | norm(X_large - y3*X_large*y3')>1 | norm(X_large - y4*X_large*y4')>tolchar
    error('norm irrep 2')
end


basis2l = sparse(basis2l);
BasisCells_irrep2 = buildBasisCells(basis2l, dim2, 4);
save(fullfile('psi1_basis','psi1_irrep2.mat'), 'BasisCells_irrep2', '-v7.3');


% --- Irrep 3 ---symmetric subspace U(2) and  conj1.) -4 conj2.) -4 conj3.) 4 conj4.) 4 conj5.) -4
%isomorphism type (S3)[1-] (S2)[1-]
dim3 = 30;
repset3l = zeros(4096,dim3);
basis3l = zeros(4096, 4*dim3);
for i = 1:dim3

    basis3l(:, (4*(i-1)+1)) = kron(basis3(:,i), v1);
    basis3l(:, (4*(i-1)+2)) = kron(basis3(:,i), v2);
    basis3l(:, (4*(i-1)+3)) = kron(basis3(:,i), v3);
    basis3l(:, (4*(i-1)+4)) = kron(basis3(:,i), v4);
    repset3l(:,i) = kron(basis3(:,i), v1);

    %test
    irrep_basis = [kron(basis3(:,i), v1)';kron(basis3(:,i), v2)';kron(basis3(:,i), v3)';kron(basis3(:,i), v4)']';
    testSubspaceInvariance(irrep_basis, y1, 10e-10)
    testSubspaceInvariance(irrep_basis, y2, 10e-10)
    testSubspaceInvariance(irrep_basis, y3, 10e-10)
    testSubspaceInvariance(irrep_basis, y4, 10e-10)
    val1 = smallBlockCharacter(irrep_basis, conj1);
    val2 = smallBlockCharacter(irrep_basis, conj2);
    val3 = smallBlockCharacter(irrep_basis, conj3);
    val4 = smallBlockCharacter(irrep_basis, conj4);
    val5 = smallBlockCharacter(irrep_basis, conj5);
    if abs(val1+4)>tolchar | abs(val2+4)>tolchar | abs(val3-4)>tolchar | abs(val4-4)>tolchar | abs(val5+4)>tolchar
        error('bad isomorphism irrep 3')
    end
end

random_matrix = rand(dim3,dim3);
X_large = basis3l*kron(random_matrix,eye(4)/4)*basis3l';
if norm(X_large - y1*X_large*y1') >tolchar | norm(X_large - y2*X_large*y2')>tolchar | norm(X_large - y3*X_large*y3')>1 | norm(X_large - y4*X_large*y4')>tolchar
    error('norm irrep 3')
end

basis3l = sparse(basis3l);
BasisCells_irrep3 = buildBasisCells(basis3l, dim3, 4);
save(fullfile('psi1_basis','psi1_irrep3.mat'), 'BasisCells_irrep3', '-v7.3');


% --- Irrep 4 ---symmetric subspace U(2) and  conj1.) -4 conj2.) 4 conj3.) -4 conj4.) 4 conj5.) -4
%isomorphism type (S3)[1+] (S2)[1-]
dim4 = 46;
repset4l = zeros(4096,dim4);
basis4l = zeros(4096, 4*dim4);
for i = 1:dim4

    basis4l(:, (4*(i-1)+1)) = kron(basis4(:,i), v1);
    basis4l(:, (4*(i-1)+2)) = kron(basis4(:,i), v2);
    basis4l(:, (4*(i-1)+3)) = kron(basis4(:,i), v3);
    basis4l(:, (4*(i-1)+4)) = kron(basis4(:,i), v4);
    repset4l(:,i) = kron(basis4(:,i), v1);

    %test
    irrep_basis = [kron(basis4(:,i), v1)';kron(basis4(:,i), v2)';kron(basis4(:,i), v3)';kron(basis4(:,i), v4)']';
    testSubspaceInvariance(irrep_basis, y1, 10e-10)
    testSubspaceInvariance(irrep_basis, y2, 10e-10)
    testSubspaceInvariance(irrep_basis, y3, 10e-10)
    testSubspaceInvariance(irrep_basis, y4, 10e-10)
    val1 = smallBlockCharacter(irrep_basis, conj1);
    val2 = smallBlockCharacter(irrep_basis, conj2);
    val3 = smallBlockCharacter(irrep_basis, conj3);
    val4 = smallBlockCharacter(irrep_basis, conj4);
    val5 = smallBlockCharacter(irrep_basis, conj5);
    if abs(val1+4)>tolchar | abs(val2-4)>tolchar | abs(val3+4)>tolchar | abs(val4-4)>tolchar | abs(val5+4)>tolchar
        error('bad isomorphism irrep 4')
    end
end


random_matrix = rand(dim4,dim4);
X_large = basis4l*kron(random_matrix,eye(4)/4)*basis4l';
if norm(X_large - y1*X_large*y1') >tolchar | norm(X_large - y2*X_large*y2')>tolchar | norm(X_large - y3*X_large*y3')>1 | norm(X_large - y4*X_large*y4')>tolchar
    error('norm irrep 4')
end


basis4l = sparse(basis4l);
BasisCells_irrep4 = buildBasisCells(basis4l, dim4, 4);
save(fullfile('psi1_basis','psi1_irrep4.mat'), 'BasisCells_irrep4', '-v7.3');


% --- Irrep 5 ---symmetric subspace U(2) and  conj1.) -8 conj2.) 0 conj3.) 0 conj4.) -4 conj5.) 4
%isomorphism type (S3)[2] (S2)[1-]
dim5 = 74;
repset5l = zeros(4096,dim5);
basis5l = zeros(4096, 2*4*dim5);
k = 0;
j = 0;

for i = 1:(dim5)

    basis5l(:, k+1) = kron(basis5(:,j+1), v1);
    basis5l(:, k+2) = kron(basis5(:,j+1), v2);
    basis5l(:, k+3) = kron(basis5(:,j+1), v3);
    basis5l(:, k+4) = kron(basis5(:,j+1), v4);
    basis5l(:, k+5) = kron(basis5(:,j+2), v1);
    basis5l(:, k+6) = kron(basis5(:,j+2), v2);
    basis5l(:, k+7) = kron(basis5(:,j+2), v3);
    basis5l(:, k+8) = kron(basis5(:,j+2), v4);
    repset5l(:,i) = kron(basis5(:,j+1), v1);

    %test
    irrep_basis = [kron(basis5(:,j+1), v1)';kron(basis5(:,j+1), v2)';kron(basis5(:,j+1), v3)';kron(basis5(:,j+1), v4)';kron(basis5(:,j+2), v1)';kron(basis5(:,j+2), v2)';kron(basis5(:,j+2), v3)';kron(basis5(:,j+2), v4)']';
    testSubspaceInvariance(irrep_basis, y1, 10e-10)
    testSubspaceInvariance(irrep_basis, y2, 10e-10)
    testSubspaceInvariance(irrep_basis, y3, 10e-10)
    testSubspaceInvariance(irrep_basis, y4, 10e-10)
    val1 = smallBlockCharacter(irrep_basis, conj1);
    val2 = smallBlockCharacter(irrep_basis, conj2);
    val3 = smallBlockCharacter(irrep_basis, conj3);
    val4 = smallBlockCharacter(irrep_basis, conj4);
    val5 = smallBlockCharacter(irrep_basis, conj5);
    if abs(val1+8)>tolchar | abs(val2)>tolchar | abs(val3)>tolchar | abs(val4+4)>tolchar | abs(val5-4)>tolchar
        error('bad isomorphism irrep 5')
    end

    j = j+2;
    k = k + 8;
end


random_matrix = rand(dim5,dim5);
X_large = basis5l*kron(random_matrix,eye(8)/8)*basis5l';
if norm(X_large - y1*X_large*y1') >tolchar | norm(X_large - y2*X_large*y2')>tolchar | norm(X_large - y3*X_large*y3')>1 | norm(X_large - y4*X_large*y4')>tolchar
    error('norm irrep 5')
end


basis5l = sparse(basis5l);
BasisCells_irrep5 = buildBasisCells(basis5l, dim5, 8);
save(fullfile('psi1_basis','psi1_irrep5.mat'), 'BasisCells_irrep5', '-v7.3');


% --- Irrep 6 ------symmetric subspace U(2) and  conj1.) 8 conj2.) 0 conj3.) 0 conj4.) -4 conj5.) -4
%isomorphism type (S3)[2] (S2)[1+]


dim6 = 94;
repset6l = zeros(4096,dim6);
basis6l = zeros(4096, 2*4*dim6);
k = 0;
j = 0;
for i = 1:(dim6)
    basis6l(:, k+1) = kron(basis6(:,j+1), v1);
    basis6l(:, k+2) = kron(basis6(:,j+1), v2);
    basis6l(:, k+3) = kron(basis6(:,j+1), v3);
    basis6l(:, k+4) = kron(basis6(:,j+1), v4);
    basis6l(:, k+5) = kron(basis6(:,j+2), v1);
    basis6l(:, k+6) = kron(basis6(:,j+2), v2);
    basis6l(:, k+7) = kron(basis6(:,j+2), v3);
    basis6l(:, k+8) = kron(basis6(:,j+2), v4);
    
    repset6l(:,i) = kron(basis6(:,j+1), v1);

    %test
    irrep_basis = [kron(basis6(:,j+1), v1)';kron(basis6(:,j+1), v2)';kron(basis6(:,j+1), v3)';kron(basis6(:,j+1), v4)';kron(basis6(:,j+2), v1)';kron(basis6(:,j+2), v2)';kron(basis6(:,j+2), v3)';kron(basis6(:,j+2), v4)']';
    testSubspaceInvariance(irrep_basis, y1, 10e-10)
    testSubspaceInvariance(irrep_basis, y2, 10e-10)
    testSubspaceInvariance(irrep_basis, y3, 10e-10)
    testSubspaceInvariance(irrep_basis, y4, 10e-10)
    val1 = smallBlockCharacter(irrep_basis, conj1);
    val2 = smallBlockCharacter(irrep_basis, conj2);
    val3 = smallBlockCharacter(irrep_basis, conj3);
    val4 = smallBlockCharacter(irrep_basis, conj4);
    val5 = smallBlockCharacter(irrep_basis, conj5);
    if abs(val1-8)>tolchar | abs(val2)>tolchar | abs(val3)>tolchar | abs(val4+4)>tolchar | abs(val5+4)>tolchar
        error('bad isomorphism irrep 6')
    end

    j = j + 2;
    k = k + 8;
end

random_matrix = rand(dim6,dim6);
X_large = basis6l*kron(random_matrix,eye(8)/8)*basis6l';
if norm(X_large - y1*X_large*y1') >tolchar | norm(X_large - y2*X_large*y2')>tolchar | norm(X_large - y3*X_large*y3')>1 | norm(X_large - y4*X_large*y4')>tolchar
    error('norm irrep 6')
end

basis6l = sparse(basis6l);
BasisCells_irrep6 = buildBasisCells(basis6l, dim6, 8);
save(fullfile('psi1_basis','psi1_irrep6.mat'), 'BasisCells_irrep6', '-v7.3');

% --- Irrep 7 --- 2D repr U(2) and  conj1.) 2 conj2.) 2 conj3.) 2 conj4.) 2 conj5.) 2
%isomorphism type (S3)[1+] (S2)[1+]
dim7 = dim1 + dim4;
repset7l = zeros(4096,dim7);
basis7l = zeros(4096, dim7*2);
k = 0;
for i = 1:dim1

    basis7l(:, k+1) = kron(basis1(:,i), v5);
    basis7l(:, k+2) = kron(basis1(:,i), v6);
    repset7l(:,i) =  kron(basis1(:,i), v5);

    %test
    irrep_basis = [kron(basis1(:,i), v5)';kron(basis1(:,i), v6)']';
    testSubspaceInvariance(irrep_basis, y1, 10e-10)
    testSubspaceInvariance(irrep_basis, y2, 10e-10)
    testSubspaceInvariance(irrep_basis, y3, 10e-10)
    testSubspaceInvariance(irrep_basis, y4, 10e-10)
    val1 = smallBlockCharacter(irrep_basis, conj1);
    val2 = smallBlockCharacter(irrep_basis, conj2);
    val3 = smallBlockCharacter(irrep_basis, conj3);
    val4 = smallBlockCharacter(irrep_basis, conj4);
    val5 = smallBlockCharacter(irrep_basis, conj5);
    if abs(val1-2)>tolchar | abs(val2-2)>tolchar | abs(val3-2)>tolchar | abs(val4-2)>tolchar | abs(val5-2)>tolchar
        error('bad isomorphism irrep 7')
    end
    k = k + 2;
end

for i = 1:dim4

    basis7l(:, k+1) = kron(basis4(:,i), v7);
    basis7l(:, k+2) = kron(basis4(:,i), v8);
    repset7l(:,i+dim1) =  kron(basis4(:,i), v7);

    %test
    irrep_basis = [kron(basis4(:,i), v7)';kron(basis4(:,i), v8)']';
    testSubspaceInvariance(irrep_basis, y1, 10e-10)
    testSubspaceInvariance(irrep_basis, y2, 10e-10)
    testSubspaceInvariance(irrep_basis, y3, 10e-10)
    testSubspaceInvariance(irrep_basis, y4, 10e-10)
    val1 = smallBlockCharacter(irrep_basis, conj1);
    val2 = smallBlockCharacter(irrep_basis, conj2);
    val3 = smallBlockCharacter(irrep_basis, conj3);
    val4 = smallBlockCharacter(irrep_basis, conj4);
    val5 = smallBlockCharacter(irrep_basis, conj5);
    if abs(val1-2)>tolchar | abs(val2-2)>tolchar | abs(val3-2)>tolchar | abs(val4-2)>tolchar | abs(val5-2)>tolchar
        error('bad isomorphism irrep 7')
    end

    k = k + 2;
end

random_matrix = rand(dim7,dim7);
X_large = basis7l*kron(random_matrix,eye(2)/2)*basis7l';
if norm(X_large - y1*X_large*y1') >tolchar | norm(X_large - y2*X_large*y2')>tolchar | norm(X_large - y3*X_large*y3')>1 | norm(X_large - y4*X_large*y4')>tolchar
    error('norm irrep 7')
end


basis7l = sparse(basis7l);
BasisCells_irrep7 = buildBasisCells(basis7l, dim7, 2);
save(fullfile('psi1_basis','psi1_irrep7.mat'), 'BasisCells_irrep7', '-v7.3');

% --- Irrep 8 --- 2D repr U(2) and  conj1.) -2 conj2.) 2 conj3.) -2 conj4.) 2 conj5.) -2
%isomorphism type (S3)[1+] (S2)[1-]

dim8 = dim4 + dim1;
repset8l = zeros(4096,dim8);
basis8l = zeros(4096, dim8*2);
k = 0;
for i = 1:dim1
    basis8l(:, k+1) = kron(basis1(:,i), v7);
    basis8l(:, k+2) = kron(basis1(:,i), v8);
    repset8l(:,i) =  kron(basis1(:,i), v7);

    %test
    irrep_basis = [kron(basis1(:,i), v7)';kron(basis1(:,i), v8)']';
    testSubspaceInvariance(irrep_basis, y1, 10e-10)
    testSubspaceInvariance(irrep_basis, y2, 10e-10)
    testSubspaceInvariance(irrep_basis, y3, 10e-10)
    testSubspaceInvariance(irrep_basis, y4, 10e-10)
    val1 = smallBlockCharacter(irrep_basis, conj1);
    val2 = smallBlockCharacter(irrep_basis, conj2);
    val3 = smallBlockCharacter(irrep_basis, conj3);
    val4 = smallBlockCharacter(irrep_basis, conj4);
    val5 = smallBlockCharacter(irrep_basis, conj5);
    if abs(val1+2)>tolchar | abs(val2-2)>tolchar | abs(val3+2)>tolchar | abs(val4-2)>tolchar | abs(val5+2)>tolchar
        error('bad isomorphism irrep 8')
    end

    k = k + 2;
end

for i = 1:dim4
    basis8l(:, k+1) = kron(basis4(:,i), v5);
    basis8l(:, k+2) = kron(basis4(:,i), v6);
    repset8l(:,i+dim1) =  kron(basis4(:,i), v5);

    %test
    irrep_basis = [kron(basis4(:,i), v5)';kron(basis4(:,i), v6)']';
    testSubspaceInvariance(irrep_basis, y1, 10e-10)
    testSubspaceInvariance(irrep_basis, y2, 10e-10)
    testSubspaceInvariance(irrep_basis, y3, 10e-10)
    testSubspaceInvariance(irrep_basis, y4, 10e-10)
    val1 = smallBlockCharacter(irrep_basis, conj1);
    val2 = smallBlockCharacter(irrep_basis, conj2);
    val3 = smallBlockCharacter(irrep_basis, conj3);
    val4 = smallBlockCharacter(irrep_basis, conj4);
    val5 = smallBlockCharacter(irrep_basis, conj5);
    if abs(val1+2)>tolchar | abs(val2-2)>tolchar | abs(val3+2)>tolchar | abs(val4-2)>tolchar | abs(val5+2)>tolchar
        error('bad isomorphism irrep 8')
    end

    k = k + 2;
end


random_matrix = rand(dim8,dim8);
X_large = basis8l*kron(random_matrix,eye(2)/2)*basis8l';
if norm(X_large - y1*X_large*y1') >tolchar | norm(X_large - y2*X_large*y2')>tolchar | norm(X_large - y3*X_large*y3')>1 | norm(X_large - y4*X_large*y4')>tolchar
    error('norm irrep 8')
end


basis8l = sparse(basis8l);
BasisCells_irrep8 = buildBasisCells(basis8l, dim8, 2);
save(fullfile('psi1_basis','psi1_irrep8.mat'), 'BasisCells_irrep8', '-v7.3');

% --- Irrep 9 --- 2D repr U(2) and  conj1.) 2 conj2.) -2 conj3.) -2 conj4.) 2 conj5.) 2
%isomorphism type (S3)[1-] (S2)[1+]

dim9 = dim2+ dim3;
repset9l = zeros(4096,dim9);
basis9l = zeros(4096, dim9*2);
k = 0;
for i = 1:dim2
    basis9l(:, k+1) = kron(basis2(:,i), v5);
    basis9l(:, k+2) = kron(basis2(:,i), v6);
    repset9l(:,i) = kron(basis2(:,i), v5);

    %test
    irrep_basis = [kron(basis2(:,i), v5)';kron(basis2(:,i), v6)']';
    testSubspaceInvariance(irrep_basis, y1, 10e-10)
    testSubspaceInvariance(irrep_basis, y2, 10e-10)
    testSubspaceInvariance(irrep_basis, y3, 10e-10)
    testSubspaceInvariance(irrep_basis, y4, 10e-10)
    val1 = smallBlockCharacter(irrep_basis, conj1);
    val2 = smallBlockCharacter(irrep_basis, conj2);
    val3 = smallBlockCharacter(irrep_basis, conj3);
    val4 = smallBlockCharacter(irrep_basis, conj4);
    val5 = smallBlockCharacter(irrep_basis, conj5);
    if abs(val1-2)>tolchar | abs(val2+2)>tolchar | abs(val3+2)>tolchar | abs(val4-2)>tolchar | abs(val5-2)>tolchar
        error('bad isomorphism irrep 9')
    end

    k = k + 2;
end

for i = 1:dim3
    basis9l(:, k+1) = kron(basis3(:,i), v7);
    basis9l(:, k+2) = kron(basis3(:,i), v8);
    repset9l(:,i+dim2) = kron(basis3(:,i), v7);

    %test
    irrep_basis = [kron(basis3(:,i), v7)';kron(basis3(:,i), v8)']';
    testSubspaceInvariance(irrep_basis, y1, 10e-10)
    testSubspaceInvariance(irrep_basis, y2, 10e-10)
    testSubspaceInvariance(irrep_basis, y3, 10e-10)
    testSubspaceInvariance(irrep_basis, y4, 10e-10)
    val1 = smallBlockCharacter(irrep_basis, conj1);
    val2 = smallBlockCharacter(irrep_basis, conj2);
    val3 = smallBlockCharacter(irrep_basis, conj3);
    val4 = smallBlockCharacter(irrep_basis, conj4);
    val5 = smallBlockCharacter(irrep_basis, conj5);
    if abs(val1-2)>tolchar | abs(val2+2)>tolchar | abs(val3+2)>tolchar | abs(val4-2)>tolchar | abs(val5-2)>tolchar
        error('bad isomorphism irrep 9')
    end

    k = k + 2;
end


random_matrix = rand(dim9,dim9);
X_large = basis9l*kron(random_matrix,eye(2)/2)*basis9l';
if norm(X_large - y1*X_large*y1') >tolchar | norm(X_large - y2*X_large*y2')>tolchar | norm(X_large - y3*X_large*y3')>1 | norm(X_large - y4*X_large*y4')>tolchar
    error('norm irrep 9')
end


basis9l = sparse(basis9l);
BasisCells_irrep9 = buildBasisCells(basis9l, dim9, 2);
save(fullfile('psi1_basis','psi1_irrep9.mat'), 'BasisCells_irrep9', '-v7.3');

% --- Irrep 10 --- 2D repr U(2) and  conj1.) -2 conj2.) -2 conj3.) 2 conj4.) 2 conj5.) -2
%isomorphism type (S3)[1-] (S2)[1-]

dim10 = dim2 + dim3;
repset10l = zeros(4096,dim10);
basis10l = zeros(4096, (30+26)*2);
k = 0;
for i = 1:dim3
    basis10l(:, k+1) = kron(basis3(:,i), v5);
    basis10l(:, k+2) = kron(basis3(:,i), v6);
    repset10l(:,i) = kron(basis3(:,i), v5);

    %test
    irrep_basis = [kron(basis3(:,i), v5)';kron(basis3(:,i), v6)']';
    testSubspaceInvariance(irrep_basis, y1, 10e-10)
    testSubspaceInvariance(irrep_basis, y2, 10e-10)
    testSubspaceInvariance(irrep_basis, y3, 10e-10)
    testSubspaceInvariance(irrep_basis, y4, 10e-10)
    val1 = smallBlockCharacter(irrep_basis, conj1);
    val2 = smallBlockCharacter(irrep_basis, conj2);
    val3 = smallBlockCharacter(irrep_basis, conj3);
    val4 = smallBlockCharacter(irrep_basis, conj4);
    val5 = smallBlockCharacter(irrep_basis, conj5);
    if abs(val1+2)>tolchar | abs(val2+2)>tolchar | abs(val3-2)>tolchar | abs(val4-2)>tolchar | abs(val5+2)>tolchar
        error('bad isomorphism irrep 10')
    end
    
    k = k + 2;
end

for i = 1:dim2
    basis10l(:, k+1) = kron(basis2(:,i), v7);
    basis10l(:, k+2) = kron(basis2(:,i), v8);
    repset10l(:,i+dim3) = kron(basis2(:,i), v7);

    irrep_basis = [kron(basis2(:,i), v7)';kron(basis2(:,i), v8)']';
    testSubspaceInvariance(irrep_basis, y1, 10e-10)
    testSubspaceInvariance(irrep_basis, y2, 10e-10)
    testSubspaceInvariance(irrep_basis, y3, 10e-10)
    testSubspaceInvariance(irrep_basis, y4, 10e-10)
    val1 = smallBlockCharacter(irrep_basis, conj1);
    val2 = smallBlockCharacter(irrep_basis, conj2);
    val3 = smallBlockCharacter(irrep_basis, conj3);
    val4 = smallBlockCharacter(irrep_basis, conj4);
    val5 = smallBlockCharacter(irrep_basis, conj5);
    if abs(val1+2)>tolchar | abs(val2+2)>tolchar | abs(val3-2)>tolchar | abs(val4-2)>tolchar | abs(val5+2)>tolchar
        error('bad isomorphism irrep 10')
    end
    k = k + 2;
end

random_matrix = rand(dim10,dim10);
X_large = basis10l*kron(random_matrix,eye(2)/2)*basis10l';
if norm(X_large - y1*X_large*y1') >tolchar | norm(X_large - y2*X_large*y2')>tolchar | norm(X_large - y3*X_large*y3')>1 | norm(X_large - y4*X_large*y4')>tolchar
    error('norm irrep 10')
end

basis10l = sparse(basis10l);
BasisCells_irrep10 = buildBasisCells(basis10l, dim10, 2);
save(fullfile('psi1_basis','psi1_irrep10.mat'), 'BasisCells_irrep10', '-v7.3');

%}
% --- Irrep 11 ---2D repr U(2) and  conj1.) -4 conj2.) 0 conj3.) 0 conj4.) -2 conj5.) 2
%isomorphism type (S3)[2] (S2)[1-]

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Irrep 11 Construction with Central Idempotents for S3
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


dim5 = 74;
dim6 = 94;
dim11 = dim5 + dim6;  % total number of copies = 168
tolchar = 1e-10;



B_small = [basis5, basis6];  % size: 512 x (2*dim5 + 2*dim6) = 512 x 336

 S3_elem{1} = eye(512);   % identity
 S3_elem{2} = x1*x2;         % replace A2 with your 512x512 matrix for element 2
 S3_elem{3} = x2*x1;         % similarly for A3
 S3_elem{4} = x1;
 S3_elem{5} = x2;
 S3_elem{6} = x1*x2*x1;

%% --- (A) Compute the central idempotent for the 2-dim S3 rep.
% For S3 the character for the 2d irrep is:
chi2d = [2, -1, -1, 0, 0, 0];
orderG = 6;
E2d = zeros(512);
for i = 1:6
    E2d = E2d + chi2d(i) * S3_elem{i};
end
E2d = (2/orderG) * E2d;  % E2d is a projection operator onto the 2d isotypic subspace

%% --- (B) Align each copy (2 columns) in basis5 using E2d.
B5_aligned = zeros(size(basis5));
for i = 1:dim5
    cols = (2*(i-1)+1):(2*i);
    V = basis5(:,cols);            % 512 x 2 block (one copy)
    V_proj = E2d * V;              % project onto canonical 2d subspace
    [Q, ~] = qr(V_proj, 0);        % orthonormalize; Q is 512 x 2
    % Heuristic: if trace(Q'*x1*Q) is negative, flip sign.
    A = Q' * x1 * Q;
    if trace(A) < 0
        Q = -Q;
    end
    B5_aligned(:,cols) = Q;
end

%% --- (C) Align each copy (2 columns) in basis6 using E2d.
B6_aligned = zeros(size(basis6));
for i = 1:dim6
    cols = (2*(i-1)+1):(2*i);
    V = basis6(:,cols);            % 512 x 2 block
    V_proj = E2d * V;              % project onto canonical 2d subspace
    [Q, ~] = qr(V_proj, 0);        % orthonormalize
    A = Q' * x1 * Q;
    if trace(A) < 0
        Q = -Q;
    end
    B6_aligned(:,cols) = Q;
end

%% --- (D) Combine the aligned bases.
B_small_aligned = [B5_aligned, B6_aligned];  % 512 x (2*dim5+2*dim6)

%% --- (E) Test invariance of the aligned combined basis with respect to x1 and x2.
X_comb = B_small_aligned * kron(rand(dim11, dim11), eye(2)/2) * B_small_aligned';
err_x1 = norm(X_comb - x1 * X_comb * x1');
err_x2 = norm(X_comb - x2 * X_comb * x2');
fprintf('Invariance error for combined aligned basis (x1): %e\n', err_x1);
fprintf('Invariance error for combined aligned basis (x2): %e\n', err_x2);

%% --- (F) Test invariance of each family individually.
X5 = B5_aligned * kron(rand(dim5,dim5), eye(2)/2) * B5_aligned';
err_B5 = norm(X5 - x1 * X5 * x1');
fprintf('Invariance error for aligned basis5 (x1): %e\n', err_B5);

X6 = B6_aligned * kron(rand(dim6,dim6), eye(2)/2) * B6_aligned';
err_B6 = norm(X6 - x1 * X6 * x1');
fprintf('Invariance error for aligned basis6 (x1): %e\n', err_B6);

%{
dim5 = 74;
dim6 = 94;
dim11 = dim5 + dim6;
repset11l = zeros(4096,dim11);

k = 0;
j = 0;
B1 = zeros(4096, 4*dim5);
for i = 1:dim5

    B1(:, k+1) = kron(basis5(:, j+1), v5);
    B1(:, k+2) = kron(basis5(:, j+1), v6);
    B1(:, k+3) = kron(basis5(:, j+2), v5);
    B1(:, k+4) = kron(basis5(:, j+2), v6);
   
    %test
    irrep_basis = [kron(basis5(:,j+1), v5)';kron(basis5(:,j+1), v6)';kron(basis5(:,j+2), v5)';kron(basis5(:,j+2), v6)']';
    testSubspaceInvariance(irrep_basis, y1, 10e-10)
    testSubspaceInvariance(irrep_basis, y2, 10e-10)
    testSubspaceInvariance(irrep_basis, y3, 10e-10)
    testSubspaceInvariance(irrep_basis, y4, 10e-10)
    val1 = smallBlockCharacter(irrep_basis, conj1);
    val2 = smallBlockCharacter(irrep_basis, conj2);
    val3 = smallBlockCharacter(irrep_basis, conj3);
    val4 = smallBlockCharacter(irrep_basis, conj4);
    val5 = smallBlockCharacter(irrep_basis, conj5);
    if abs(val1+4)>tolchar | abs(val2)>tolchar | abs(val3)>tolchar | abs(val4+2)>tolchar | abs(val5-2)>tolchar
        error('bad isomorphism irrep 11')
    end
    j = j + 2;
    k = k + 4;
end


B2 = zeros(4096, 4*dim6);
k = 0;
j = 0;
for i = 1:dim6

    B2(:, k+1) = kron(basis6(:, j+1), v7);
    B2(:, k+2) = kron(basis6(:, j+1), v8);
    B2(:, k+3) = kron(basis6(:, j+2), v7);
    B2(:, k+4) = kron(basis6(:, j+2), v8);

    %test
    irrep_basis = [kron(basis6(:,j+1), v7)';kron(basis6(:,j+1), v8)';kron(basis6(:,j+2), v7)';kron(basis6(:,j+2), v8)']';
    testSubspaceInvariance(irrep_basis, y1, 10e-10)
    testSubspaceInvariance(irrep_basis, y2, 10e-10)
    testSubspaceInvariance(irrep_basis, y3, 10e-10)
    testSubspaceInvariance(irrep_basis, y4, 10e-10)
    val1 = smallBlockCharacter(irrep_basis, conj1);
    val2 = smallBlockCharacter(irrep_basis, conj2);
    val3 = smallBlockCharacter(irrep_basis, conj3);
    val4 = smallBlockCharacter(irrep_basis, conj4);
    val5 = smallBlockCharacter(irrep_basis, conj5);
    if abs(val1+4)>tolchar | abs(val2)>tolchar | abs(val3)>tolchar | abs(val4+2)>tolchar | abs(val5-2)>tolchar
        error('bad isomorphism irrep 11')
    end

    k = k + 4;
    j = j + 2;
end

B1 = sparse(B1);
B2 = sparse(B2);


basis11l = [B1, B2];

% --- (Optional) Build repset11l from basis11l (one representative vector per copy)
repset11l = zeros(4096, dim11);
k = 0;
for i = 1:dim11
    repset11l(:, i) = basis11l(:, k+1);
    k = k + 4;
end





random_matrix = rand(dim11,dim11);
X_large = basis11l*kron(random_matrix,eye(4)/4)*basis11l';
if norm(X_large - y1*X_large*y1') >tolchar | norm(X_large - y2*X_large*y2')>tolchar | norm(X_large - y3*X_large*y3')>1 | norm(X_large - y4*X_large*y4')>tolchar
    error('norm irrep 11')
else 
    fprintf('mystery')
end
%}
%{
basis11l = sparse(basis11l);
BasisCells_irrep11 = buildBasisCells(basis11l, dim11, 4);
save(fullfile('psi1_basis','psi1_irrep11.mat'), 'BasisCells_irrep11', '-v7.3');
%}
%{
% --- Irrep 12 ---2D repr U(2) and  conj1.) 4 conj2.) 0 conj3.) 0 conj4.) -2 conj5.) -2
%isomorphism type (S3)[2] (S2)[1+]
dim5 = 74;
dim6 = 94;

dim12 = dim5+dim6;

repset12l = zeros(4096,dim12);
basis12l = zeros(4096, dim12*4);

k = 0;
j = 0;
for i = 1:dim6
    basis12l(:, k+1) = kron(basis6(:,j+1), v5);
    basis12l(:, k+2) = kron(basis6(:,j+1), v6);
    basis12l(:, k+3) = kron(basis6(:,j+2), v5);
    basis12l(:, k+4) = kron(basis6(:,j+2), v6);
    repset12l(:,i) = kron(basis6(:,j+1), v5);

    %test
    irrep_basis = [kron(basis6(:,j+1), v5)';kron(basis6(:,j+1), v6)';kron(basis6(:,j+2), v5)';kron(basis6(:,j+2), v6)']';
    testSubspaceInvariance(irrep_basis, y1, 10e-10)
    testSubspaceInvariance(irrep_basis, y2, 10e-10)
    testSubspaceInvariance(irrep_basis, y3, 10e-10)
    testSubspaceInvariance(irrep_basis, y4, 10e-10)
    val1 = smallBlockCharacter(irrep_basis, conj1);
    val2 = smallBlockCharacter(irrep_basis, conj2);
    val3 = smallBlockCharacter(irrep_basis, conj3);
    val4 = smallBlockCharacter(irrep_basis, conj4);
    val5 = smallBlockCharacter(irrep_basis, conj5);
    if abs(val1-4)>tolchar | abs(val2)>tolchar | abs(val3)>tolchar | abs(val4+2)>tolchar | abs(val5+2)>tolchar
        error('bad isomorphism irrep 12')
    end

    k = k + 4;
    j = j + 2;
end
j = 0;
for i = 1:dim5
    basis12l(:, k+1) = kron(basis5(:,j+1), v7);
    basis12l(:, k+2) = kron(basis5(:,j+1), v8);
    basis12l(:, k+3) = kron(basis5(:,j+2), v7);
    basis12l(:, k+4) = kron(basis5(:,j+2), v8);
    repset12l(:,i+dim6) = kron(basis5(:,j+1), v7);
    %test

    irrep_basis = [kron(basis5(:,j+1), v7)';kron(basis5(:,j+1), v8)';kron(basis5(:,j+2), v7)';kron(basis5(:,j+2), v8)']';
    testSubspaceInvariance(irrep_basis, y1, 10e-10)
    testSubspaceInvariance(irrep_basis, y2, 10e-10)
    testSubspaceInvariance(irrep_basis, y3, 10e-10)
    testSubspaceInvariance(irrep_basis, y4, 10e-10)
    val1 = smallBlockCharacter(irrep_basis, conj1);
    val2 = smallBlockCharacter(irrep_basis, conj2);
    val3 = smallBlockCharacter(irrep_basis, conj3);
    val4 = smallBlockCharacter(irrep_basis, conj4);
    val5 = smallBlockCharacter(irrep_basis, conj5);
    if abs(val1-4)>tolchar | abs(val2)>tolchar | abs(val3)>tolchar | abs(val4+2)>tolchar | abs(val5+2)>tolchar
        error('bad isomorphism irrep 12')
    end

    k = k + 4;
    j = j + 2;
end

random_matrix = rand(dim12,dim12);
X_large = basis12l*kron(random_matrix,eye(4)/4)*basis12l';
if norm(X_large - y1*X_large*y1') >tolchar | norm(X_large - y2*X_large*y2')>tolchar | norm(X_large - y3*X_large*y3')>1 | norm(X_large - y4*X_large*y4')>tolchar
    error('norm irrep 12')
end

basis12l = sparse(basis12l);
BasisCells_irrep12 = buildBasisCells(basis12l, dim12, 4);
save(fullfile('psi1_basis','psi1_irrep12.mat'), 'BasisCells_irrep12', '-v7.3');
%}
%{
save(fullfile('repset_data','repset1l.mat'),'repset1l','-v7.3');
save(fullfile('repset_data','repset2l.mat'),'repset2l','-v7.3');
save(fullfile('repset_data','repset3l.mat'),'repset3l','-v7.3');
save(fullfile('repset_data','repset4l.mat'),'repset4l','-v7.3');
save(fullfile('repset_data','repset5l.mat'),'repset5l','-v7.3');
save(fullfile('repset_data','repset6l.mat'),'repset6l','-v7.3');
save(fullfile('repset_data','repset7l.mat'),'repset7l','-v7.3');
save(fullfile('repset_data','repset8l.mat'),'repset8l','-v7.3');
save(fullfile('repset_data','repset9l.mat'),'repset9l','-v7.3');
save(fullfile('repset_data','repset10l.mat'),'repset10l','-v7.3');
save(fullfile('repset_data','repset11l.mat'),'repset11l','-v7.3');
save(fullfile('repset_data','repset12l.mat'),'repset12l','-v7.3');

save(fullfile('repset_data','basis1l.mat'),'basis1l','-v7.3');
save(fullfile('repset_data','basis2l.mat'),'basis2l','-v7.3');
save(fullfile('repset_data','basis3l.mat'),'basis3l','-v7.3');
save(fullfile('repset_data','basis4l.mat'),'basis4l','-v7.3');
save(fullfile('repset_data','basis5l.mat'),'basis5l','-v7.3');
save(fullfile('repset_data','basis6l.mat'),'basis6l','-v7.3');
save(fullfile('repset_data','basis7l.mat'),'basis7l','-v7.3');
save(fullfile('repset_data','basis8l.mat'),'basis8l','-v7.3');
save(fullfile('repset_data','basis9l.mat'),'basis9l','-v7.3');
save(fullfile('repset_data','basis10l.mat'),'basis10l','-v7.3');
save(fullfile('repset_data','basis11l.mat'),'basis11l','-v7.3');
save(fullfile('repset_data','basis12l.mat'),'basis12l','-v7.3');


%% Section 2: PARTIAL-TRACE TRANSFORMATIONS
% The idea is that each "BasisCells_irrepN" is a d-by-d cell array (with d = dim of the irrep)
% where each cell is a 4096 x 4096 matrix.
% We apply 4 transformation functions (written in swapped form if desired) to each cell.
%
% For example, transformationFuncs{1} now is re‐defined so that the mapping
% corresponds to the desired constraint. (Adjust the subsystem indices as needed.)
transformationFuncs{1} = @(X) PartialTrace(X, 2, [512,2,4]);  
transformationFuncs{2} = @(X) kron(speye(8)/8, PartialTrace(X, [1,3], [8,64,2,4]));
transformationFuncs{3} = @(X) PartialTrace(X, [1,3,4], [8,8,8,2,2,2]);
transformationFuncs{4} = @(X) kron(PartialTrace(X, [1,3,4,6], [8,8,8,2,2,2]), speye(2)/2);

outputFolders = { 'partial_trace_1constraint_left', ...
                  'partial_trace_1constraint_right', ...
                  'partial_trace_2constraint_left', ...
                  'partial_trace_2constraint_right' };
for k = 1:numel(outputFolders)
    if ~exist(outputFolders{k}, 'dir'), mkdir(outputFolders{k}); end
end

if ~exist('psi1_basis','dir')
    error('Folder "psi1_basis" not found. Please build the basis first.');
end

for irrepN = 1:12
    inFile = fullfile('psi1_basis', sprintf('psi1_irrep%d.mat', irrepN));
    if ~exist(inFile, 'file')
        fprintf('Warning: Irrep file %s not found, skipping.\n', inFile);
        continue;
    end
    dataStruct = load(inFile);
    varNames = fieldnames(dataStruct);
    if isempty(varNames), continue; end
    basisVarName = varNames{1};  % e.g. "BasisCells_irrep3"
    cellArray = dataStruct.(basisVarName);  % a d-by-d cell array
    [dRows, dCols] = size(cellArray);
    if dRows~=dCols
        warning('Irrep%d: cell array is %dx%d, skipping partial trace.\n', irrepN, dRows, dCols);
        continue;
    end

    for alpha = 1:4
        D = cell(dRows,dCols);  % initialize new cell array for transformed blocks
        for i = 1:dRows
            for j = 1:dCols
                blockX = cellArray{i,j};  % each should be 4096x4096
                [rr, cc] = size(blockX);
                if rr ~= 4096 || cc ~= 4096
                    D{i,j} = [];
                    continue;
                end
                % If the maximum absolute value is below tol, treat as zero.
                if max(abs(blockX(:))) < tol
                    D{i,j} = [];
                else
                    try
                        D{i,j} = transformationFuncs{alpha}(blockX);
                    catch me
                        warning('Irrep%d cell(%d,%d) alpha=%d: Error in PartialTrace: %s', irrepN, i, j, alpha, me.message);
                        D{i,j} = [];
                    end
                end
            end
        end
        outFile = fullfile(outputFolders{alpha}, sprintf('partial_trace_irrep%d.mat', irrepN));
        if exist(outFile, 'file')
            save(outFile, 'D', '-append');
        else
            save(outFile, 'D', '-v7.3');
        end
    end
    fprintf('Partial-trace done for Irrep %d.\n', irrepN);
end



%% Section 3: APPLY ISOMETRIES

% 3A: First-Constraint Isometries
if ~exist('firstConstraintIsometries','var')
    % Build them if not already built.
    x1 = kron(speye(8), kron(swap(2), kron(speye(2), kron(swap(2), speye(2)))));
    x2 = kron(speye(8), kron(speye(2), kron(swap(2), kron(speye(2), swap(2)))));
    x3 = kron(speye(8), swap(8));
    G22_fc = replab.PermutationGroup.of([2 1 3 5 4 6], [1 3 2 4 6 5], [4 5 6 1 2 3]);
    disp(['Order of G22 (first constraint): ', num2str(G22_fc.order)]);
    PRep_fc = repByImages(G22_fc, 'C', 2^9, ...
                 'preimages', {[2 1 3 5 4 6], [1 3 2 4 6 5], [4 5 6 1 2 3]}, ...
                 'images', {x1,x2,x3});
    PDec_fc = PRep_fc.decomposition;

    
    basis1_fc = sparse(PDec_fc.component(1).basis());
    basis2_fc = sparse(PDec_fc.component(2).basis());
    basis3_fc = sparse(PDec_fc.component(3).basis());
    basis4_fc = sparse(PDec_fc.component(4).basis());
    
    repset5_fc = sparse(2^9,PDec_fc.component(5).multiplicity());
    for i = 1:72
        repset5_fc(:,i) = sparse(PDec_fc.component(5).irrep(i).basis(1));
    end
    repset6_fc = sparse(2^9,PDec_fc.component(6).multiplicity());
    for i = 1:88
        repset6_fc(:,i) = sparse(PDec_fc.component(6).irrep(i).basis(1));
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
    firstConstraintIsometries = {rep1l, rep2l, rep3l, rep4l, rep5l, rep6l, rep7l, rep8l, rep9l, rep10l, rep11l, rep12l};
end

numIsoFolders_first = 12;
for m = 1:numIsoFolders_first
    isoFolder = sprintf('projected_by_first_constraint_isometry_%d', m);
    if ~exist(isoFolder,'dir'), mkdir(isoFolder); end
    for sideName = ["left","right"]
        partialTraceFolder = sprintf('partial_trace_1constraint_%s', sideName);
        outSubfolder = fullfile(isoFolder, partialTraceFolder);
        if ~exist(outSubfolder,'dir'), mkdir(outSubfolder); end
        filesList = dir(fullfile(partialTraceFolder, 'partial_trace_irrep*.mat'));
        V = firstConstraintIsometries{m};
        for fidx = 1:length(filesList)
            inFile = fullfile(partialTraceFolder, filesList(fidx).name);
            dStruct = load(inFile);
            varNames = fieldnames(dStruct);
            if isempty(varNames), continue; end
            Dcell = dStruct.(varNames{1});
            [dRows, dCols] = size(Dcell);
            Dproj = cell(dRows,dCols);
            for i = 1:dRows
                for j = 1:dCols
                    blockX = Dcell{i,j};
                    if isempty(blockX)
                        Dproj{i,j} = [];
                    else
                        Dproj{i,j} = V' * blockX * V;
                    end
                end
            end
            outFile = fullfile(outSubfolder, filesList(fidx).name);
            S = struct(); S.D = Dproj;
            if exist(outFile,'file')
                save(outFile, '-append', '-struct', 'S');
            else
                save(outFile, '-struct', 'S', '-v7.3');
            end
        end
    end
end

%% 3B: Second-Constraint Isometries
x1_sec = kron(swap(2), speye(2));
x2_sec = kron(speye(2), swap(2));
G22_sec = replab.PermutationGroup.of([2 1 3], [1 3 2]);
disp(['Order of G22 (sec): ', num2str(G22_sec.order)]);
PRep_sec = repByImages(G22_sec, 'C', 2^3, 'preimages', {[2 1 3],[1 3 2]}, 'images', {x1_sec,x2_sec});
PDec_sec = PRep_sec.decomposition;
basis1_sec = sparse(PDec_sec.component(1).basis());
basis2_sec = sparse(PDec_sec.component(2).basis());

repset_basis2_sec = sparse(8,2);
for i = 1:2
    repset_basis2_sec(:,i) = PDec_sec.component(2).irrep(i).basis(1);
end

% For second constraint, assume the intended output is 32-dimensional.
rep1l_second_const = sparse(32, 2*size(basis1_sec,2));
k = 0;
for i = 1:size(basis1_sec,2)
    % Using a simple kron with a fixed 2x? factor.
    rep1l_second_const(:, k+1) = kron(basis1_sec(:,i), kron([1;0],[1;0]));
    rep1l_second_const(:, k+2) = kron(basis1_sec(:,i), kron([1;0],[0;1]));
    k = k + 2;
end
rep2l_second_const = sparse(32, 2*size(repset_basis2_sec,2));
k = 0;
for i = 1:size(repset_basis2_sec,2)
    rep2l_second_const(:, k+1) = kron(repset_basis2_sec(:,i), kron([1;0],[1;0]));
    rep2l_second_const(:, k+2) = kron(repset_basis2_sec(:,i), kron([1;0],[0;1]));
    k = k +2;
end
secondConstraintIsometries = {rep1l_second_const, rep2l_second_const};

numIsoFolders_second = 2;
for m = 1:numIsoFolders_second
    isoFolder = sprintf('projected_by_secondConstraint_isometry_%d', m);
    if ~exist(isoFolder,'dir'), mkdir(isoFolder); end
    for sideName = ["left","right"]
        partialTraceFolder = sprintf('partial_trace_2constraint_%s', sideName);
        outSubfolder = fullfile(isoFolder, partialTraceFolder);
        if ~exist(outSubfolder,'dir'), mkdir(outSubfolder); end
        filesList = dir(fullfile(partialTraceFolder, 'partial_trace_irrep*.mat'));
        W = secondConstraintIsometries{m};
        for fidx = 1:length(filesList)
            inFile = fullfile(partialTraceFolder, filesList(fidx).name);
            dStruct = load(inFile);
            varNames = fieldnames(dStruct);
            if isempty(varNames), continue; end
            Dcell = dStruct.(varNames{1});
            [dRows, dCols] = size(Dcell);
            Dproj = cell(dRows, dCols);
            for i = 1:dRows
                for j = 1:dCols
                    blockX = Dcell{i,j};
                    if isempty(blockX)
                        Dproj{i,j} = [];
                    else
                        Dproj{i,j} = W' * blockX * W;
                    end
                end
            end
            outFile = fullfile(outSubfolder, filesList(fidx).name);
            S = struct(); S.D = Dproj;
            if exist(outFile,'file')
                save(outFile, '-append', '-struct', 'S');
            else
                save(outFile, '-struct', 'S', '-v7.3');
            end
        end
    end
end

%% 3C: PRELOAD DOWN-PROJECTION DATA & PRECOMPUTE NONZERO INDICES
% --- For First Constraint ---
numIsoFolders_first = 12;
numIrreps = 12;
dims_first = [74,26,30,46,74,94,120,120,56,56,168,168];
D_right_first = cell(numIsoFolders_first,1);
D_left_first  = cell(numIsoFolders_first,1);
for m = 1:numIsoFolders_first
    D_right_first{m} = cell(numIrreps,1);
    D_left_first{m} = cell(numIrreps,1);
    for n = 1:numIrreps
        fileRight = fullfile(sprintf('projected_by_first_constraint_isometry_%d', m), ...
                              'partial_trace_1constraint_right', sprintf('partial_trace_irrep%d.mat', n));
        dataR = load(fileRight); D_right_first{m}{n} = dataR.D;
        fileLeft = fullfile(sprintf('projected_by_first_constraint_isometry_%d', m), ...
                             'partial_trace_1constraint_left', sprintf('partial_trace_irrep%d.mat', n));
        dataL = load(fileLeft); D_left_first{m}{n} = dataL.D;
    end
end

m_out = [];
for m_temp = 1:numIsoFolders_first
    for n_temp = 1:numIrreps
        d_temp = dims_first(n_temp);
        for i_temp = 1:d_temp
            for j_temp = 1:d_temp
                if ~isempty(D_right_first{m_temp}{n_temp}{i_temp,j_temp})
                    [rr, cc] = size(D_right_first{m_temp}{n_temp}{i_temp,j_temp});
                    if rr == cc
                        m_out = rr;
                        break;
                    end
                end
            end
            if ~isempty(m_out), break; end
        end
        if ~isempty(m_out), break; end
    end
    if ~isempty(m_out), break; end
end

nonzeroIndices_right_first = cell(numIsoFolders_first, numIrreps);
nonzeroIndices_left_first  = cell(numIsoFolders_first, numIrreps);
for m = 1:numIsoFolders_first
    for n = 1:numIrreps
        d = dims_first(n);
        nzR = []; nzL = [];
        for i = 1:d
            for j = 1:d
                if ~isempty(D_right_first{m}{n}{i,j}) && nnz(D_right_first{m}{n}{i,j}) > 0
                    if max(abs(D_right_first{m}{n}{i,j}(:))) < tol, continue; end
                    nzR = [nzR; i,j]; %#ok<AGROW>
                end
                if ~isempty(D_left_first{m}{n}{i,j}) && nnz(D_left_first{m}{n}{i,j}) > 0
                    if max(abs(D_left_first{m}{n}{i,j}(:))) < tol, continue; end
                    nzL = [nzL; i,j]; %#ok<AGROW>
                end
            end
        end
        nonzeroIndices_right_first{m,n} = nzR;
        nonzeroIndices_left_first{m,n}  = nzL;
    end
end

activeConstraint_first = false(numIsoFolders_first,1);
for m = 1:numIsoFolders_first
    total_nz_R = 0; total_nz_L = 0;
    for n = 1:numIrreps
        total_nz_R = total_nz_R + size(nonzeroIndices_right_first{m,n},1);
        total_nz_L = total_nz_L + size(nonzeroIndices_left_first{m,n},1);
    end
    if total_nz_R > 0 || total_nz_L > 0
        activeConstraint_first(m) = true;
    end
end

% --- For Second Constraint ---
numIsoFolders_second = 2;
dims_second = dims_first; % assume same
D_right_second = cell(numIsoFolders_second,1);
D_left_second  = cell(numIsoFolders_second,1);
for m = 1:numIsoFolders_second
    D_right_second{m} = cell(numIrreps,1);
    D_left_second{m} = cell(numIrreps,1);
    for n = 1:numIrreps
        fileRight = fullfile(sprintf('projected_by_secondConstraint_isometry_%d', m), ...
                              'partial_trace_2constraint_right', sprintf('partial_trace_irrep%d.mat', n));
        dataR = load(fileRight); D_right_second{m}{n} = dataR.D;
        fileLeft = fullfile(sprintf('projected_by_secondConstraint_isometry_%d', m), ...
                             'partial_trace_2constraint_left', sprintf('partial_trace_irrep%d.mat', n));
        dataL = load(fileLeft); D_left_second{m}{n} = dataL.D;
    end
end

m_out_second = [];
for m_temp = 1:numIsoFolders_second
    for n_temp = 1:numIrreps
        d_temp = dims_second(n_temp);
        for i_temp = 1:d_temp
            for j_temp = 1:d_temp
                if ~isempty(D_right_second{m_temp}{n_temp}{i_temp,j_temp})
                    [rr, cc] = size(D_right_second{m_temp}{n_temp}{i_temp,j_temp});
                    if rr == cc
                        m_out_second = rr;
                        break;
                    end
                end
            end
            if ~isempty(m_out_second), break; end
        end
        if ~isempty(m_out_second), break; end
    end
    if ~isempty(m_out_second), break; end
end


nonzeroIndices_right_second = cell(numIsoFolders_second, numIrreps);
nonzeroIndices_left_second  = cell(numIsoFolders_second, numIrreps);
for m = 1:numIsoFolders_second
    for n = 1:numIrreps
        d = dims_second(n);
        nzR = []; nzL = [];
        for i = 1:d
            for j = 1:d
                if ~isempty(D_right_second{m}{n}{i,j}) && nnz(D_right_second{m}{n}{i,j}) > 0
                    if max(abs(D_right_second{m}{n}{i,j}(:))) < tol, continue; end
                    nzR = [nzR; i,j]; %#ok<AGROW>
                end
                if ~isempty(D_left_second{m}{n}{i,j}) && nnz(D_left_second{m}{n}{i,j}) > 0
                    if max(abs(D_left_second{m}{n}{i,j}(:))) < tol, continue; end
                    nzL = [nzL; i,j]; %#ok<AGROW>
                end
            end
        end
        nonzeroIndices_right_second{m,n} = nzR;
        nonzeroIndices_left_second{m,n} = nzL;
    end
end

activeConstraint_second = false(numIsoFolders_second,1);
for m = 1:numIsoFolders_second
    total_nz_R = 0; total_nz_L = 0;
    for n = 1:numIrreps
        total_nz_R = total_nz_R + size(nonzeroIndices_right_second{m,n},1);
        total_nz_L = total_nz_L + size(nonzeroIndices_left_second{m,n},1);
    end
    if total_nz_R > 0 || total_nz_L > 0
        activeConstraint_second(m) = true;
    end
end

%% --------------------------------------------------------------
%% Save Precomputed Data for Future CVX Runs
%% --------------------------------------------------------------
if ~exist('final_data','dir')
    mkdir('final_data');
end
save(fullfile('final_data','final_precompute.mat'), ...
     'D_left_first','D_right_first','D_left_second','D_right_second', ...
     'nonzeroIndices_left_first','nonzeroIndices_right_first','nonzeroIndices_left_second','nonzeroIndices_right_second', ...
     'activeConstraint_first','activeConstraint_second', ...
     'm_out','m_out_second','dims_first','dims_second', ...
     'numIsoFolders_first','numIsoFolders_second','numIrreps');

disp('Precomputation done. Data saved in final_data/final_precompute.mat');
%}
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%  From this point on, we can clear our workspace and load only the precomputed data,
%%  then run the CVX optimization as many times as desired.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%clear;
%load(fullfile('final_data','final_precompute.mat'));
%disp('Loaded precomputed data from final_data/final_precompute.mat');
%{
%% --------------------------------------------------------------
%% Compute Output Dimensions for Each Isometry Folder (First Constraint)
%% --------------------------------------------------------------
numIsoFolders_first = numel(D_right_first);
m_out_first = zeros(numIsoFolders_first,1);
for m = 1:numIsoFolders_first
    found = false;
    for n = 1:numIrreps
        d = dims_first(n);
        if isempty(D_right_first{m}{n})
            continue;
        end
        for i = 1:d
            for j = 1:d
                if ~isempty(D_right_first{m}{n}{i,j})
                    [rr, cc] = size(D_right_first{m}{n}{i,j});
                    if rr==cc
                        m_out_first(m) = rr;
                        found = true;
                        break;
                    end
                end
            end
            if found, break; end
        end
        if found, break; end
    end
    if ~found
        warning('No nonempty block found for isometry folder m=%d in first constraint. Skipping this folder.', m);
    else
        fprintf('First constraint, isometry folder m=%d: detected block dimension = %d.\n', m, m_out_first(m));
    end
end

%% --------------------------------------------------------------
%% Compute Output Dimensions for Each Isometry Folder (Second Constraint)
%% --------------------------------------------------------------
numIsoFolders_second = numel(D_right_second);
m_out_second = zeros(numIsoFolders_second,1);
for m = 1:numIsoFolders_second
    found = false;
    for n = 1:numIrreps
        d = dims_second(n);
        if isempty(D_right_second{m}{n})
            continue;
        end
        for i = 1:d
            for j = 1:d
                if ~isempty(D_right_second{m}{n}{i,j})
                    [rr, cc] = size(D_right_second{m}{n}{i,j});
                    if rr==cc
                        m_out_second(m) = rr;
                        found = true;
                        break;
                    end
                end
            end
            if found, break; end
        end
        if found, break; end
    end
    if ~found
        warning('No nonempty block found for isometry folder m=%d in second constraint. Skipping this folder.', m);
    else
        fprintf('Second constraint, isometry folder m=%d: detected block dimension = %d.\n', m, m_out_second(m));
    end
end





p = 0.15;  % flip with probability 0.15
bitflip = {
    sqrt(1-p)*eye(2), ...
    sqrt(p)*[0 1; 1 0]
};

lambda = 0.3;  % dephasing probability
phasedamping = {
    [1 0; 0 sqrt(1-lambda)], ...
    [0 0; 0 sqrt(lambda)]
};

gamma = 0.2;
amplitudedamping = {
    [1 0; 0 sqrt(1-gamma)], ...
    [0 sqrt(gamma); 0 0]
};


Choi = makeTripleChoiWithReorderAndTensor(bitflip);
dims = [2,2,2,2,2,2,2,2,2,2,2,2];
perm = [1,2,3,7,8,9,4,5,6,10,12,11];
Choi_swap = PermuteSystems(Choi,perm,dims);
Choi = 1/2*(Choi + Choi_swap);
H = applyDownProjections(Choi);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% 3D: CVX OPTIMIZATION MODEL (Using the Correct Output Dimensions)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
cvx_precision medium
cvx_solver Mosek
cvx_begin sdp
    % --- Declare 12 CVX matrix variables (one per irrep) ---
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
    variable X12(168,168) hermitian semidefinite

    % Normalization:
    trace(X1)+trace(X2)+trace(X3)+trace(X4)+trace(X5)+trace(X6)+...
    trace(X7)+trace(X8)+trace(X9)+trace(X10)+ trace(X11)+trace(X12) == 1;

    Xvars = {X1, X2, X3, X4, X5, X6, X7, X8, X9, X10, X11, X12};

    
    % --- First-Constraint: For each isometry folder m=1:12 ---
    for m = 1:numIsoFolders_first
        if activeConstraint_first(m)
            curr_dim = m_out_first(m);
            Y_right = sparse(curr_dim, curr_dim);
            Y_left  = sparse(curr_dim, curr_dim);
            for n = 1:numIrreps
                nzR = nonzeroIndices_right_first{m,n};
                for k_idx = 1:size(nzR,1)
                    i_idx = nzR(k_idx,1);
                    j_idx = nzR(k_idx,2);
                    blockR = D_right_first{m}{n}{i_idx,j_idx};
                    if ~isempty(blockR) && all(size(blockR)==[curr_dim, curr_dim])
                        Y_right = Y_right + Xvars{n}(i_idx,j_idx) * blockR;
                    else
                        warning('First constraint: Skipping block from m=%d, n=%d, (i,j)=(%d,%d) due to dimension mismatch.', m, n, i_idx, j_idx);
                    end
                end
                nzL = nonzeroIndices_left_first{m,n};
                for k_idx = 1:size(nzL,1)
                    i_idx = nzL(k_idx,1);
                    j_idx = nzL(k_idx,2);
                    blockL = D_left_first{m}{n}{i_idx,j_idx};
                    if ~isempty(blockL) && all(size(blockL)==[curr_dim, curr_dim])
                        Y_left = Y_left + Xvars{n}(i_idx,j_idx) * blockL;
                    else
                        warning('First constraint: Skipping block (left) from m=%d, n=%d, (i,j)=(%d,%d) due to dimension mismatch.', m, n, i_idx, j_idx);
                    end
                end
            end
            Y_left == Y_right;
        end
    end

    % --- Second-Constraint: For each isometry folder m=1:2 ---
    for m = 1:numIsoFolders_second
        if activeConstraint_second(m)k = k + 4;
    j = j + 2;
            curr_dim = m_out_second(m);
            Y_right_sec = sparse(curr_dim, curr_dim);
            Y_left_sec  = sparse(curr_dim, curr_dim);
            for n = 1:numIrreps
                nzR = nonzeroIndices_right_second{m,n};
                for k_idx = 1:size(nzR,1)
                    i_idx = nzR(k_idx,1);
                    j_idx = nzR(k_idx,2);
                    blockR = D_right_second{m}{n}{i_idx,j_idx};
                    if ~isempty(blockR) && all(size(blockR)==[curr_dim, curr_dim])
                        Y_right_sec = Y_right_sec + Xvars{n}(i_idx,j_idx) * blockR;
                    else
                        warning('Second constraint: Skipping block from m=%d, n=%d, (i,j)=(%d,%d) due to dimension mismatch.', m, n, i_idx, j_idx);
                    end
                end
                nzL = nonzeroIndices_left_second{m,n};
                for k_idx = 1:size(nzL,1)
                    i_idx = nzL(k_idx,1);
                    j_idx = nzL(k_idx,2);
                    blockL = D_left_second{m}{n}{i_idx,j_idx};
                    if ~isempty(blockL) && all(size(blockL)==[curr_dim, curr_dim])
                        Y_left_sec = Y_left_sec + Xvars{n}(i_idx,j_idx) * blockL;
                    else
                        warning('Second constraint: Skipping block (left) from m=%d, n=%d, (i,j)=(%d,%d) due to dimension mismatch.', m, n, i_idx, j_idx);
                    end
                end
            end
            Y_left_sec == Y_right_sec;
        end
    end
    
    Objective = trace(Xvars{1} * H{1}) +trace(Xvars{2} * H{2}) +trace(Xvars{3} * H{3}) +trace(Xvars{4} * H{4}) ...
        + trace(Xvars{5} * H{5}) +trace(Xvars{6} * H{6}) + trace(Xvars{7} * H{7}) +trace(Xvars{8} * H{8}) ...
        +trace(Xvars{9} * H{9}) +trace(Xvars{10} * H{10}) + trace(Xvars{11} * H{11}) +trace(Xvars{12} * H{12});
    
    maximize(64*real(Objective));
cvx_end

disp('CVX optimization completed successfully.');
%}

%[err1, err2] = checkConstraints(X_large);
%}
%% ===== Additional Routine (1): Build X_large^sol from the SDP solution =====
function X_large = buildXlarge(Xvars)
    % Xvars is a cell array {X1, X2, ..., X12} of the solution matrices
    % for the 12 irreps. We assume that the files psi1_irrepN.mat exist in folder
    % 'psi1_basis' and that each file contains a d-by-d cell array named, for example,
    % "BasisCells_irrepN". The vector of irrep dimensions is defined as follows:
    dims = [74,26,30,46,74,94,120,120,56,56,168,168];
    X_large = sparse(4096,4096);  % The final large operator is 4096 x 4096.
    
    % Loop over each irrep n = 1:12
    for n = 1:12
        d_n = dims(n);
        % Load the cell array of basis elements for irrep n.
        fileName = fullfile('psi1_basis', sprintf('psi1_irrep%d.mat', n));
        if ~exist(fileName, 'file')
            error('File %s does not exist.', fileName);
        end
        data = load(fileName);
        fieldNames = fieldnames(data);
        BasisCells = data.(fieldNames{1});  % Assume the cell array is the first variable
        
        % For each cell (i,j) in the d_n-by-d_n cell array, add
        %   X_n(i,j) * BasisCells{i,j}
        X_n = Xvars{n};  % d_n x d_n
        for i = 1:d_n
            for j = 1:d_n
                % Only add if the cell is nonempty.
                if ~isempty(BasisCells{i,j})
                    % Multiply the scalar from X_n by the basis element.
                    X_large = X_large + X_n(i,j) * BasisCells{i,j};
                end
            end
        end
    end
end

%% ===== Additional Routine (2): Check the constraints on X_large^sol =====
function [err1, err2] = checkConstraints(X_large)
    % This function applies the four transformation functions to X_large and
    % computes the Frobenius norm differences:
    %
    %   err1 = ||T1(X_large) - T2(X_large)||_F,
    %   err2 = ||T3(X_large) - T4(X_large)||_F.
    %
    % These norms should be near zero if the constraints are (approximately) satisfied.
    
    transformationFuncs{1} = @(X) PartialTrace(X, 2, [512,2,4]);  
    transformationFuncs{2} = @(X) kron(speye(8)/8, PartialTrace(X, [1,3], [8,64,2,4]));
    transformationFuncs{3} = @(X) PartialTrace(X, [1,3,4], [8,8,8,2,2,2]);
    transformationFuncs{4} = @(X) kron(PartialTrace(X, [1,3,4,6], [8,8,8,2,2,2]), speye(2)/2);
    
    % Apply them:
    T1 = transformationFuncs{1}(X_large);
    T2 = transformationFuncs{2}(X_large);
    T3 = transformationFuncs{3}(X_large);
    T4 = transformationFuncs{4}(X_large);
    
    err1 = norm(T1 - T2, 'fro');
    err2 = norm(T3 - T4, 'fro');
    
    fprintf('Frobenius norm difference for constraint pair 1: %e\n', err1);
    fprintf('Frobenius norm difference for constraint pair 2: %e\n', err2);
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% LOCAL FUNCTION DEFINITIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function Cells = buildBasisCells(basisL, d, r)
    % Builds a d-by-d cell array such that
    %   Cells{i,j} = basisL * kron(E, speye(r)) * basisL'
    % where E is a sparse d-by-d matrix with a 1 at (i,j).
    Cells = cell(d, d);
    for i = 1:d
        for j = 1:d
            E = sparse(d, d);
            E(i,j) = 1;
            Cells{i,j} = basisL * kron(E, speye(r)/r) * basisL';
        end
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


function H = applyDownProjections(X_large)
    % X_large is assumed to be a 4096x4096 sparse or full matrix.

    % Preallocate the cell array to hold the 12 results:
    H = cell(12,1);

    % For each n from 1 to 12, load the file "repset_data/repset%dl.mat"
    % (which should contain a variable named "repset{n}").
    for n = 1:12
        % Build the file name, e.g. "repset_data/repset1l.mat", ...
        matFile = fullfile('repset_data', sprintf('repset%dl.mat', n));
        if ~exist(matFile, 'file')
            error('File %s not found.', matFile);
        end

        % Load the file; we assume the variable inside is named, e.g. "repset1"
        dataStruct = load(matFile);
        varName = sprintf('repset%dl', n);  % e.g. "repset1", "repset2", ...
        if ~isfield(dataStruct, varName)
            error('Variable "%s" not found in file %s.', varName, matFile);
        end
        
        % repset is a 4096 x r_n matrix, for some r_n < 4096
        repset = dataStruct.(varName);
        % Form Hn = repset' * X_large * repset
        H{n} = repset' * X_large * repset;
    end
end

function bigOp = makeTripleChoiWithReorderAndTensor(krausOps)
% makeTripleChoiWithReorderAndTensor:
%   1) Builds the single-qubit Choi matrix for channel N from Kraus operators.
%   2) Forms the triple-tensor Choi(N^{\otimes 3}) => dimension 64x64.
%   3) Reorders the factor structure from (A1A1')(A2A2')(A3A3')
%      to (A1A2A3)(A1'A2'A3') using QETLAB's PermuteSystems.
%   4) Tensors it with:
%        - identity on 3 qubits (8x8),
%        - maximally entangled 2-qubit projector (4x4),
%        - identity on 1 qubit (2x2).
%      => final dimension 4096 x 4096.
%
%   The final operator is bigOp = kron(kron(kron( reorderChoi, Id3 ), phiProj ), Id1).

    % 1) Single-qubit Choi
    choiSingle = buildSingleQubitChoi(krausOps);   % 4x4

    % 2) Triple: dimension 64x64, but in factor order: (A1,A1') (A2,A2') (A3,A3')
    choiTriple_naive = kron(kron(choiSingle, choiSingle), choiSingle);

    % 3) Reorder to (A1,A2,A3)(A1',A2',A3')
    %    We'll treat the triple system as 6 qubits of dimension 2 each:
    %    the ordering is [1,2],[3,4],[5,6], i.e. (Ai,Ai').
    %    We want [1,3,5, 2,4,6].
    reorderChoi = PermuteSystems(choiTriple_naive, [1 3 5 2 4 6], [2 2 2 2 2 2]);

    % 4) Now build the final 4096x4096 by tensoring with:
    %      - identity on 3 qubits (8x8)
    %      - max ent on 2 qubits (4x4)
    %      - identity on 1 qubit (2x2)
    Id3 = speye(8);
    Id1 = speye(2);
    % max ent 2-qubit, dimension 4:
    phi = 1/sqrt(2)*[1;0;0;1];   % vector in 4-d
    phiProj = phi*phi';         % 4x4 projector

    bigOp = kron(kron(kron(reorderChoi, Id3), phiProj), Id1);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function choiMat = buildSingleQubitChoi(krausOps)
% buildSingleQubitChoi:
%   Takes a cell array of single-qubit Kraus ops {K1,K2,...} each 2x2,
%   returns the standard Choi matrix in 4x4.
    d = 2;
    ketOmega = zeros(d*d,1);
    for k = 1:d
        idx = (k-1)*d + k; % position
        ketOmega(idx) = 1;
    end
    OmegaProj = ketOmega * ketOmega';
    scalefac = 1/d;  % = 1/2 for single qubit

    choiMat = sparse(4,4);
    for a = 1:numel(krausOps)
        Ka = krausOps{a}; % 2x2
        Ka_tens_I = kron(Ka, eye(d)); % 4x4
        block = Ka_tens_I * OmegaProj * Ka_tens_I';
        choiMat = choiMat + block;
    end
    choiMat = scalefac * choiMat;
end

function X_large = combine_small_matrices(Xvars)
X_large = zeros(4096,4096);
mult = [4;4;4;4;8;8;2;2;2;2;4;4;4;4];
for n = 12:12
        % Build the file name, e.g. "repset_data/repset1l.mat", ...
        matFile = fullfile('repset_data', sprintf('basis%dl.mat', n));
        
        dataStruct = load(matFile);
        varName = sprintf('basis%dl', n); 

        
        % repset is a 4096 x r_n matrix, for some r_n < 4096
        basis = dataStruct.(varName);
        % Form Hn = repset' * X_large * repset
        X_large = X_large +  basis * kron(Xvars{n},eye(mult(n))/mult(n)) * basis';
    
end
end


function testSubspaceInvariance(basisL, G, tol)
    % testSubspaceInvariance checks that the subspace spanned by the
    % columns of basisL is invariant under the action of G.
    %
    % Inputs:
    %   basisL : an N-by-n matrix whose n columns span the irreducible subspace.
    %   G      : an N-by-N matrix representing a group generator.
    %   tol    : (optional) tolerance for numerical comparisons.
    %
    if nargin < 3, tol = 1e-10; end
    % Compute the projector onto the subspace.
    % (If basisL is not orthonormal, use the pseudo–inverse.)
    P = basisL * basisL';
    
    % Loop over the basis vectors.
    for j = 1:size(basisL,2)
        v = basisL(:, j);
        w = G * v;
        if norm(w - P * w) > tol
            error('Subspace invariance test FAILED for vector %d (||w - P*w|| = %g)', j, norm(w-P*w));
        end
    end
end

function U = random_unitary_2x2()
    % Generate a random 2x2 complex matrix with normally distributed entries.
    A = randn(2) + 1i * randn(2);
    
    % Compute the QR decomposition of A.
    [Q, R] = qr(A);
    
    % Adjust Q so that the diagonal of R has positive real entries.
    % This ensures that Q is uniformly distributed (Haar measure).
    % Compute the phases from the diagonal of R.
    d = diag(R);
    lambda = d ./ abs(d);  % these are unit complex numbers (phases)
    
    % Multiply Q by these phases.
    U = Q * diag(lambda);
end
function chi = smallBlockCharacter(basisL, G)
    M = basisL' * (G * basisL);
    
    % The character is the trace of the representation matrix.
    chi = trace(M);
end
