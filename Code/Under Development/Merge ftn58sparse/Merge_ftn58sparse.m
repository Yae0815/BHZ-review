S1 = load('Slab_ftnsparse.mat');        f1 = S1.ftn58sparse;
S2 = load('Surface_mass_ftnsparse.mat'); f2 = S2.ftn58sparse;

N  = f1.norb;
H1 = sparse(f1.ij(:,1), f1.ij(:,2), f1.tt, N, N);
H2 = sparse(f2.ij(:,1), f2.ij(:,2), f2.tt, N, N);

H  = H1 + H2;
H  = 0.5*(H + H');   % 強化厄米性

[I,J,T] = find(H);
f_out        = f1;               % 繼承 bulk 其他欄位
f_out.ij     = [I,J];
f_out.tt     = T;
[~,ord]      = sortrows(f_out.ij,[1 2]);
f_out.ij     = f_out.ij(ord,:);
f_out.tt     = f_out.tt(ord);

ftn58sparse = f_out;
save('Merged_ftnsparse.mat','ftn58sparse','-v7');
