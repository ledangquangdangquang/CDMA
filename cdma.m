clc; clear; close all;

M = 4; % Số mức điều chế QAM
N = 10; % mã ở xung đồng hồ PN chạy nhanh gấp 10 lần dữ liệu data ở S

S = [1 0 1;
       0 1 0;
       0 0 1];

[U, B] = size(S);
SS = kron(S, ones(1,N));
L = B*N;

Gpoly = [4 3 0]; % Hệ số đa thức sinh x^4 + x^3 + 1
IC = [1 1 1 1;
      1 1 1 0;
      1 1 0 0];

PN = zeros(U, L);
for u = 1:U
    hpn = comm.PNSequence('Polynomial',Gpoly, ...
                          'SamplesPerFrame',L, ...
                          'InitialConditions',IC(u,:));
    PN(u,:) = hpn()';
end

A = xor(SS, PN);
disp("A = "); disp(A);

k_bits = log2(M);
Lsym = L / k_bits;

Bsym = zeros(U, Lsym);
for u = 1:U
    Bsym(u,:) = qam1(A(u,:), M);
end

disp("B = "); disp(Bsym);

C = sum(Bsym, 1);
disp("C = "); disp(C);

D = C;
disp("D = "); disp(D);

E =  qamde1(D, M);
disp("E = "); disp(E);

E_users = repmat(E, U, 1);
F = xor(E_users, PN);
disp("F = "); disp(F);

Fblk = reshape(F.', N, []);
Gvec = sum(Fblk,1);
Gmat = reshape(Gvec, B, []).';
disp("G = "); disp(Gmat);

R = Gmat > N/2;
disp("R = "); disp(R);
disp("BITERROR = "); disp(biterr(R,S));