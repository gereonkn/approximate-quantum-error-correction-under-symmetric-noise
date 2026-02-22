

addpath('replab/replab');
addpath(genpath('QETLAB-0.9'));

tol = 1e-15;
tolchar = 1e-10;


if ~exist('repset_data','dir')
    mkdir('repset_data');
end
[basis1, basis2, basis3, basis4, basis5, basis6] = computeSourceBases();

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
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

% --- Irrep 11 ---2D repr U(2) and  conj1.) -4 conj2.) 0 conj3.) 0 conj4.) -2 conj5.) 2
%isomorphism type (S3)[2] (S2)[1-]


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


basis11l = sparse(basis11l);
BasisCells_irrep11 = buildBasisCells(basis11l, dim11, 4);
save(fullfile('psi1_basis','psi1_irrep11.mat'), 'BasisCells_irrep11', '-v7.3');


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


basis12l = sparse(basis12l);
BasisCells_irrep12 = buildBasisCells(basis12l, dim12, 4);
save(fullfile('psi1_basis','psi1_irrep12.mat'), 'BasisCells_irrep12', '-v7.3');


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


function [basis1, basis2, basis3, basis4, basis5, basis6] = computeSourceBases()
    % Compute the irreducible decomposition and return the six source bases.
    % (For brevity, only the parts needed to extract basis1,...,basis6 are shown.)
    x1 = kron(swap(2), kron(speye(2), kron(swap(2), kron(speye(2), kron(swap(2), speye(2))))));
    x2 = kron(speye(2), kron(swap(2), kron(speye(2), kron(swap(2), kron(speye(2), swap(2))))));
    x3 = kron(speye(8), swap(8));
    
    G22 = replab.PermutationGroup.of([2 1 3 5 4 6 8 7 9], [1 3 2 4 6 5 7 9 8], [1 2 3 7 8 9 4 5 6]);
    disp(['Order of G22: ', num2str(G22.order)]);
    PRep = repByImages(G22, 'C', 2^9, ...
             'preimages', {[2 1 3 5 4 6 8 7 9], [1 3 2 4 6 5 7 9 8], [1 2 3 7 8 9 4 5 6]}, ...
             'images', {x1, x2, x3});
    PDec = PRep.decomposition;
    
    basis1 = PDec.component(1).basis();
    basis2 = PDec.component(2).basis();
    basis3 = PDec.component(3).basis();
    basis4 = PDec.component(4).basis();
    % For components 5 and 6, build basis5 and basis6:
    basis5 = zeros(512, 148);
    k = 0;
    for i = 1:74
        basis5(:, k+1) = PDec.component(5).irrep(i).basis(1);
        basis5(:, k+2) = PDec.component(5).irrep(i).basis(2);
        k = k + 2;
    end
    basis6 = zeros(512, 188);
    k = 0;
    for i = 1:94
        basis6(:, k+1) = PDec.component(6).irrep(i).basis(1);
        basis6(:, k+2) = PDec.component(6).irrep(i).basis(2);
        k = k + 2;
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

function U = random_unitary_2x2()
    % Generates a random 2x2 unitary matrix.
    A = randn(2) + 1i*randn(2);
    [Q, R] = qr(A);
    d = diag(R);
    lambda = d./abs(d);
    U = Q*diag(lambda);
end

function testSubspaceInvariance(basisL, G, tol)
    % Checks that the subspace spanned by columns of basisL is invariant under G.
    if nargin < 3, tol = 1e-10; end
    P = basisL * basisL';
    for j = 1:size(basisL,2)
        v = basisL(:,j);
        w = G*v;
        if norm(w - P*v) > tol
            error('Subspace invariance test FAILED for vector %d (||w-P*v|| = %g)', j, norm(w-P*v));
        end
    end
end

function chi = smallBlockCharacter(basisL, G)
    % Returns the trace of the representation matrix M = basisL'*(G*basisL)
    M = basisL' * (G * basisL);
    chi = trace(M);
end

function Cells = buildBasisCells(basisL, d, r)
    % Builds a d-by-d cell array such that
    %   Cells{i,j} = basisL * kron(E, speye(r)/r) * basisL'
    % where E is a d-by-d matrix with a 1 at (i,j).
    Cells = cell(d, d);
    for i = 1:d
        for j = 1:d
            E = sparse(d, d);
            E(i,j) = 1;
            Cells{i,j} = basisL * kron(E, speye(r)/r) * basisL';
        end
    end
end