% ArcsControlのテスト用スクリプト
% Yokokura, Yuki 2026/12/30
% OfflineFunction.cc と同じ条件で計算する。Control System Toolbox が必要。
clc;
clear;
format longE;
here = fileparts(mfilename('fullpath'));
cc = load(fullfile(here,'..','031_制御器実装','ArcsControlTest.mat'));
logFile = fullfile(here,'arcsctrl_results_m.txt');
diary off;
if exist(logFile,'file'), delete(logFile); end
diary(logFile);
try
    %% プラントとリアプノフ方程式
    disp('◆ プラント状態空間モデル');
    Ap = [-1 -2 -9; 0 -1 -7; -2 6 -1]
    bp = [1;0;0]
    cp = [1 0 0]
    sys = ss(Ap,bp,cp,0);
    Qp = eye(3);
    disp('◆ 連続リアプノフ方程式');
    Xp = lyap(Ap,Qp)
    fprintf('|| AX + XA'' + Q || = %e\n',norm(Ap*Xp + Xp*Ap' + Qp));
    disp('◆ 離散リアプノフ方程式');
    Xpd = dlyap(Ap,Qp)
    fprintf('|| AXA'' - X + Q || = %e\n',norm(Ap*Xpd*Ap' - Xpd + Qp));

    disp('◆ 原点極を含む場合（一意解なし）');
    Az = [-3.4182 0; 1 0];
    Bz = [4.4545e3 -9.0909e3; 0 0];
    try
        Xz = lyap(Az,Bz*Bz')
    catch singularCase
        fprintf('lyap: %s\n',singularCase.message);
    end

    %% グラミアンと平衡実現
    disp('◆ 可制御・可観測グラミアンと可制御性・可観測性行列');
    Wc = gram(sys,'c')
    Wo = gram(sys,'o')
    Uc = ctrb(Ap,bp)
    Uo = obsv(Ap,cp)
    disp('◆ 平衡実現');
    % 状態の符号が異なる場合もあるため、変換の残差も確認する。
    [balanced,hsv,Tl,Tr] = balreal(sys);
    Aph = balanced.A
    bph = balanced.B
    cph = balanced.C
    Wch = gram(balanced,'c');
    Woh = gram(balanced,'o');
    fprintf('|| Wc - Wo || = %e\n',norm(Wc-Wo));
    fprintf('|| Wch - Woh || = %e\n',norm(Wch-Woh));
    disp('Tl*Wc*Tl'' - Tr''*Wo*Tr'); disp(Tl*Wc*Tl' - Tr'*Wo*Tr);
    disp('Tl*Tr'); disp(Tl*Tr);
    fprintf('|| Aph - Tl*Ap*Tr || = %e\n',norm(Aph-Tl*Ap*Tr));

    %% 二慣性系の離散化とシステム判定
    disp('◆ 離散化');
    Ts = 100e-6;
    Jl = 1; Dl = 0.3; Ds = 1; Ks = 500;
    Jm = 1e-4; Dm = 0.1; Rg = 100; Kt = 0.04;
    Atc = [-(Dl+Ds)/Jl, Ks/Jl, Ds/(Jl*Rg);
           -1, 0, 1/Rg;
           Ds/(Jm*Rg), -Ks/(Jm*Rg), -(Ds/Rg^2+Dm)/Jm];
    Btc = [0 -1/Jl; 0 0; Kt/Jm 0];
    Btc2 = Btc(:,1);
    Ct = eye(3);
    Ct2 = [0 0 1];
    Sys2 = ss(Atc,Btc,Ct,zeros(3,2));
    Sys2d = c2d(Sys2,Ts,'zoh');
    Atd = Sys2d.A
    Btd = Sys2d.B
    disp('◆ システムの判定');
    Ao = [1 1; 4 -2];
    Bo = [1 -1; 1 -1];
    Co = [-1 1; 1 -1];
    StblAtc = isstable(Sys2)
    StblAp = isstable(sys)
    StblAz = all(real(eig(Az)) < 0)
    ObsvAo = rank(obsv(Ao,Co)) == 2
    ObsvAtc = rank(obsv(Atc,Ct)) == 3
    ObsvAtc2 = rank(obsv(Atc,Ct2)) == 3
    CtrbAo = rank(ctrb(Ao,Bo)) == 2
    CtrbAtc = rank(ctrb(Atc,Btc)) == 3
    CtrbAtc2 = rank(ctrb(Atc,Btc2)) == 3

    %% 可観測正準形式（ACL_OBSV と同じ状態順序）
    disp('◆ 正準形式への変換');
    Acn1 = [-1 2 3; 0 -1 7; -2 2 -5]
    bcn1 = [1;0;0]
    ccn1 = [1 0 0]
    [Pnum,Pden] = ss2tf(Acn1,bcn1,ccn1,0);
    Acn1t = [zeros(1,2); eye(2)];
    Acn1t(:,3) = -flipud(Pden(2:end).');
    bcn1t = flipud(Pnum(2:end).');
    ccn1t = [0 0 1];
    Pcn1 = obsv(Acn1t,ccn1t) \ obsv(Acn1,ccn1);
    disp('Acn1t'); disp(Acn1t);
    disp('bcn1t'); disp(bcn1t);
    disp('ccn1t'); disp(ccn1t);
    disp('Pcn1'); disp(Pcn1);
    fprintf('|| P*A - At*P || = %e, || P*b - bt || = %e\n', ...
        norm(Pcn1*Acn1-Acn1t*Pcn1),norm(Pcn1*bcn1-bcn1t));

    %% 応答比較（初期状態ゼロ、単位ステップ）
    % k1,k5,k6 は C++ の配列番号 1:20。最初の GetOutput は k=0。
    disp('◆ 離散系状態空間モデル');
    Ad1 = [-0.2516 -0.1684; 2.784 0.3549]
    bd1 = [0;3]
    cd1 = [0 1]
    Kfin = 20;
    Sys1 = ss(Ad1,bd1,cd1,0,1);
    compareStep(1,'y1',Sys1,1,Kfin,cc.k1-1,cc.y1,cc.y1n);
    disp('◆ 離散系伝達関数');
    Sys5 = tf([2 0],[4 0 3 -1],1);
    Sys6 = tf([2 1 0],[4 0 3],1);
    compareStep(5,'y5',Sys5,1,Kfin,cc.k5-1,cc.y5,cc.y5n);
    compareStep(6,'y6',Sys6,1,Kfin,cc.k6-1,cc.y6,[]);

    disp('◆ 連続系状態空間モデル');
    disp('Atc'); disp(Atc); disp('Btc'); disp(Btc); disp('Ct'); disp(Ct);
    Nsim = 100;
    Ts2 = 10e-3;
    Ts2b = 100e-3;
    % SetInput2(1,0) に対応する第1入力だけを選択する。
    compareStep(2,'y2',Sys2(:,1),Ts2,Nsim,cc.t2,cc.y2,cc.y2n);
    A2b = [0 1 0; 0 0 1; -2.5 -2 -1.5];
    Sys2b = ss(A2b,[0;0;1],[-1.5 -1 -0.5],2);
    Sys2c = ss(Az,Bz,eye(2),zeros(2));
    compareStep(21,'y2b',Sys2b,Ts2b,Nsim,cc.t2b,cc.y2b,[]);
    compareStep(22,'y2c',Sys2c(:,1),Ts2b,Nsim,cc.t2c,cc.y2c,[]);

    disp('◆ 連続系伝達関数');
    Ts3 = 100e-3;
    Sys3 = tf(9,[1 1.5 9]);
    Sys4 = tf([4 5 6 7],[2 3 4 5]);
    compareStep(3,'y3',Sys3,Ts3,Nsim,cc.t3,cc.y3,cc.y3n);
    compareStep(4,'y4',Sys4,Ts3,Nsim,cc.t4,cc.y4,[]);

    %% 極配置と状態オブザーバ
    disp('◆ 極配置法による状態オブザーバゲイン設計');
    % 1出力で重根を指定するため、双対系のアッカーマン法を使用する。
    Ap1 = Ap
    bp1 = bp
    cp1 = cp
    p1 = -5*ones(1,3);
    kov1 = acker(Ap1.',cp1.',p1).'
    Ap2 = [-Dl/Jl Ks/Jl 0 -1/Jl;
           -1 0 1/Rg 0;
           0 -Ks/(Jm*Rg) -Dm/Jm 0;
           0 0 0 0]
    bp2 = [0;0;Kt/Jm;0]
    cp2 = [0 0 1 0]
    g = 300;
    p2 = -g*ones(1,4);
    kov2 = acker(Ap2.',cp2.',p2).'
    kov21 = -Jm*Rg*(Dl-2*Jl*g)*(Dl^2-2*Dl*Jl*g+2*Jl^2*g^2-2*Ks*Jl)/(Jl^3*Ks);
    kov22 = (-Jm*Dl^2*Rg^2+4*Jm*Dl*Jl*Rg^2*g-6*Jm*Jl^2*Rg^2*g^2 ...
             +Ks*Jl^2+Jm*Ks*Jl*Rg^2)/(Jl^2*Ks*Rg);
    kov23 = -(Dl*Jm+Dm*Jl-4*Jl*Jm*g)/(Jl*Jm);
    kov24 = -Jl*Jm*Rg*g^4/Ks;
    kov2Exact = [kov21;kov22;kov23;kov24]
    fprintf('max |kov2 - 解析解| = %e\n',norm(kov2-kov2Exact,inf));
    disp('◆ 状態オブザーバの状態方程式係数');
    Ao1 = Ap1-kov1*cp1
    Bo1 = [bp1 kov1]
    Co1 = eye(3)
    % 重根の固有値は丸め誤差に敏感なので特性多項式で比較する。
    fprintf('Ao1 特性多項式の相対誤差 = %e\n',norm(poly(Ao1)-poly(p1))/norm(poly(p1)));
    fprintf('Ao2 特性多項式の相対誤差 = %e\n', ...
        norm(poly(Ap2-kov2*cp2)-poly(p2))/norm(poly(p2)));
catch err
    diary off;
    rethrow(err);
end
diary off;

function compareStep(fig,name,model,dt,n,t,y,yn)
    % MATLAB は時刻方向が行、ArcsControl は列。先取り出力用に1点追加する。
    time = (0:n)'*dt;
    assert(numel(t)==n && max(abs(t(:)-time(1:n))) < 1e-12, ...
        '%s: 時刻データが一致しません。',name);
    ref = step(model,time);
    assert(isequal(size(y),[size(ref,2) n]),'%s: 出力サイズが不正です。',name);
    if ~isempty(yn)
        assert(isequal(size(yn),size(y)),'%s: 先取り出力サイズが不正です。',name);
    end
    figure(fig); clf;
    for j = 1:size(y,1)
        subplot(size(y,1),1,j);
        if isdt(model)
            stairs(time,ref(:,j),'b-');
            xLabel = 'k';
        else
            plot(time,ref(:,j),'b-');
            xLabel = 'Time [s]';
        end
        hold on;
        plot(time(1:n),y(j,:).','ro');
        labels = {'MATLAB','GetOutput'};
        fprintf('%s(%d) max |GetOutput - MATLAB| = %e\n', ...
            name,j,max(abs(y(j,:).'-ref(1:n,j))));
        if ~isempty(yn)
            plot(time(2:end),yn(j,:).','gx');
            labels{end+1} = 'GetNextOutput';
            fprintf('%s(%d) max |GetNextOutput - MATLAB| = %e\n', ...
                name,j,max(abs(yn(j,:).'-ref(2:end,j))));
        end
        hold off;
        grid on;
        xlabel(xLabel);
        ylabel(sprintf('%s(%d)',name,j));
        legend(labels,'Location','best');
        if j==1, title(['MATLAB / ArcsControl : ' name]); end
    end
end
