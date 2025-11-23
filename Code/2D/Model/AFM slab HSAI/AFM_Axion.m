clear all


%% ===== Slab Builder (AFM along z, open boundary) =====
Nlayer = 20;                 % 層數
ms     = [0 0 1];           % AFM 軸向
Delta  = 0.0;               % 交換強度（用你上方的數值）
nb_orb = 4;                 % 每層 4 軌
NORBIT = nb_orb * Nlayer;

%%-- System Parameters --%%
M = 1; Bx = 0.6; By = 0.6; Bz = 0.6;
Ax = 1.0; Ay = 1.0; Az = 1.0;

% ----------------------------------------------------------------------------------
%%--First Term --%%
%%% Gamma0
ftn58_G0_11 = [[1 1 (M-2*Bx-2*By-2*Bz) 0 0 0];[1 1 Bx 1 0 0];[1 1 Bx -1 0 0]...
              ;[1 1 By 0 1 0];[1 1 By 0 -1 0];[1 1 Bz 0 0 1];[1 1 Bz 0 0 -1]];

ftn58_G0_22 = ftn58_G0_11;
ftn58_G0_22(:,1:2) = ftn58_G0_11(:,1:2) + 1;
ftn58_G0_22(:,3)   = (-1)*ftn58_G0_11(:,3);

ftn58_G0_33 = ftn58_G0_11;
ftn58_G0_33(:,1:2) = ftn58_G0_11(:,1:2) + 2;

ftn58_G0_44 = ftn58_G0_11;
ftn58_G0_44(:,1:2) = ftn58_G0_11(:,1:2) + 3;
ftn58_G0_44(:,3)   = (-1)*ftn58_G0_11(:,3);

ftn58_G0    = [ftn58_G0_11;ftn58_G0_22;ftn58_G0_33;ftn58_G0_44];

%%% Gamma1
Ax = 0.5*Ax;
ftn58_G1 = [[1 4 Ax*(1/2i) 1 0 0];[2 3 Ax*(1/2i) 1 0 0];[3 2 Ax*(1/2i) 1 0 0];[4 1 Ax*(1/2i) 1 0 0];
            [1 4 -Ax*(1/2i) -1 0 0];[2 3 -Ax*(1/2i) -1 0 0];[3 2 -Ax*(1/2i) -1 0 0];[4 1 -Ax*(1/2i) -1 0 0]];

%%% Gamma2
Ay = 0.5*Ay;
ftn58_G2 = [[1 4 (-1i)*Ay*(1/2i) 0 1 0];[1 4 (-1)*(-1i)*Ay*(1/2i) 0 -1 0];
            [2 3 (-1i)*Ay*(1/2i) 0 1 0];[2 3 (-1)*(-1i)*Ay*(1/2i) 0 -1 0];
            [3 2 (1i)*Ay*(1/2i) 0 1 0];[3 2 (-1)*(1i)*Ay*(1/2i) 0 -1 0];
            [4 1 (1i)*Ay*(1/2i) 0 1 0];[4 1 (-1)*(1i)*Ay*(1/2i) 0 -1 0];];

%%% Gamma3
Az = 0.5*Az;
ftn58_G3 = [[1 2 Az*(1/2i) 0 0 1];[1 2 -Az*(1/2i) 0 0 -1];
            [2 1 Az*(1/2i) 0 0 1];[2 1 -Az*(1/2i) 0 0 -1];
            [3 4 -Az*(1/2i) 0 0 1];[3 4 Az*(1/2i) 0 0 -1];
            [4 3 -Az*(1/2i) 0 0 1];[4 3 Az*(1/2i) 0 0 -1];];

%%--Second Term --%%
msx = 0.5*ms(1); msy = 0.5*ms(2); msz = ms(3);
ftn58_Sx = [[1 3 msx*Delta 0 0 0];[2 4 msx*Delta 0 0 0];[3 1 msx*Delta 0 0 0];[4 2 msx*Delta 0 0 0]];
ftn58_Sy = [[1 3 (-1i)*msy*Delta 0 0 0];[2 4 (-1i)*msy*Delta 0 0 0];
             [3 1 (1i)*msy*Delta 0 0 0];[4 2 (1i)*msy*Delta 0 0 0]];
ftn58_Sz = [[1 1 msz*Delta 0 0 0];[2 2 msz*Delta 0 0 0];
             [3 3 -msz*Delta 0 0 0];[4 4 -msz*Delta 0 0 0]];
ftn58_Spin = [ftn58_Sx; ftn58_Sy; ftn58_Sz];
% --- 1) 拆出 in-plane 與 z-coupling ---
% 你的 ftn58_* 變數目前都是「單層、含 Bloch 位移」的列表 [i j val dx dy dz]
% 將 dz==0 的保留為 in-plane；dz==±1 的分流到 z-coupling
is_inplane = @(A) (A(:,6)==0);         % 第6欄是 dz
is_zplus   = @(A) (A(:,6)==+1);
is_zminus  = @(A) (A(:,6)==-1);

G0 = ftn58_G0; G1 = ftn58_G1; G2 = ftn58_G2; G3 = ftn58_G3;
Sx = ftn58_Sx; Sy = ftn58_Sy; Sz = ftn58_Sz;

H_in   = [G0(is_inplane(G0),:);
          G1(is_inplane(G1),:);
          G2(is_inplane(G2),:);
          G3(is_inplane(G3),:)];             % 若 G3 也有 dz=0 的項就進來，否則多數情況為空
Hz_p1  = [G0(is_zplus(G0),:);  G3(is_zplus(G3),:)];   % 將 +1 距離的項視為 T
Hz_m1  = [G0(is_zminus(G0),:); G3(is_zminus(G3),:)];  % 將 -1 距離的項視為 T'

% --- 2) 升維到 N 層：mapping 函數把 (layer,orbital) -> 全域軌號 ---
map = @(ell, a) (ell-1)*nb_orb + a;          % ell:1..Nlayer, a:1..4

ftn58_slab = [];

% (a) 每層複製 in-plane（保持 dx,dy，並將 dz=0）
for ell = 1:Nlayer
    blk = H_in;
    blk(:,1) = arrayfun(@(x) map(ell,x), blk(:,1));  % i
    blk(:,2) = arrayfun(@(x) map(ell,x), blk(:,2));  % j
    blk(:,6) = 0;                                     % dz=0（在超胞內）
    ftn58_slab = [ftn58_slab; blk];
end

% (b) 相鄰層間加入 z-coupling（把 dz=±1 變成層間連結，且在超胞內 dz=0）
% 正向 (ell -> ell+1)：來自原本 dz=+1 的列
for ell = 1:Nlayer-1
    blk = Hz_p1;
    blk(:,1) = arrayfun(@(x) map(ell,  x), blk(:,1));
    blk(:,2) = arrayfun(@(x) map(ell+1,x), blk(:,2));
    blk(:,6) = 0;     % now real-space link within supercell
    ftn58_slab = [ftn58_slab; blk];
end
% 反向 (ell <- ell+1)：來自原本 dz=-1 的列
for ell = 1:Nlayer-1
    blk = Hz_m1;
    blk(:,1) = arrayfun(@(x) map(ell+1,x), blk(:,1));
    blk(:,2) = arrayfun(@(x) map(ell,  x), blk(:,2));
    blk(:,6) = 0;
    ftn58_slab = [ftn58_slab; blk];
end

% (c) AFM 交換項：每層交替 +/- Δ (ms·S)，放在 on-site（dx=dy=dz=0）
% 直接重用你已經寫好的 Sx,Sy,Sz 的「單層 on-site 模板」
AFM_single = ftn58_Spin;    % 這是 4x4 的 on-site 列表集合
for ell = 1:Nlayer
    sgn = (-1)^ell;   % AFM 交替
    blk = AFM_single; blk(:,3) = sgn * blk(:,3);    % 交換振幅交替符號
    blk(:,1) = arrayfun(@(x) map(ell,x), blk(:,1));
    blk(:,2) = arrayfun(@(x) map(ell,x), blk(:,2));
    blk(:,4:6) = 0;   % on-site
    ftn58_slab = [ftn58_slab; blk];
end

% --- 3) 打包成 ftn58：更新標頭、索引 ---
nbond = size(ftn58_slab,1);
ftn58 = [(1:nbond)' ftn58_slab];
ftn58 = [[NORBIT nbond 0 0 0 0 0]; ftn58];   % 注意第一欄改為 NORBIT

save ftn58.mat ftn58
eval('run TBHmftn.m');
eval('run band_ftn.m');