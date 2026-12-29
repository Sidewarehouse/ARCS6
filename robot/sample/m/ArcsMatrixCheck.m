% ARCS-Matrix行列演算チェック用MATLABコード
% Yokokura, Yuki 2026/12/29
clc;
clear;
%format short
format longE
delete('arcsmat_results_m.txt');
diary('arcsmat_results_m.txt');

disp '◆ 行列宣言とセットのテスト'
A = [
	1,  1,  1 ;
	2,  3, -2 ;
	3, -1,  1
];
B = [
	5,  1, -3 ;
	3, -1,  7 ;
	4,  2, -5
];
C = A;
size(A)
A
B
C

disp '◆ 縦ベクトルの[]オペレータによる要素アクセスのテスト'
alpha = [
	1 ;
	2 ;
	3 ;
	4 ;
	5
];
size(alpha)
alpha
alpha(3)
alpha(3) = 6;
alpha

disp '◆ 行列の()オペレータによる要素アクセスのテスト'
B(1,1)
B(1,2)
B(1,3)
B(2,1)
B(2,2)
B(2,3)
B(3,1)
B(3,2)
B(3,3)
B(2,3) = 0;
B
B(2,3) = 7;
B

disp '◆ 演算子のテスト'
C = +A
C = -A
C = A + B
C = A + 3
C = A - 3
C = A - B
C = A*B
C = A*2
C = A/2
C = C + A
C = C + 2
C = C - A
C = C - 1
C = C*A
C = C*2
C = A^0
C = A^1
C = A^2
C = A^3
C = A.*B
C = A./B
C = 3 + A
C = 3 - A
C = 2*A

fprintf('\n');
disp '★ ソート関連の関数'
A = [10 -12 4 8; 6 -9 8 0; 2 3 11 -2; 1 1 9 3];
sortA1 = sort(A)
Asrt1 = [10 -12 8;6 -9 0;2 3 -2;1 1 3]
Ysrt1 = sort(Asrt1,1,'ascend')
Ysrt1 = sort(Asrt1,1,'descend')
Ysrt1 = sort(Asrt1,2,'ascend')
Ysrt1 = sort(Asrt1,2,'descend')
Ysrt1x = sort(Asrt1,1)
Ysrt2x = sort(Asrt1,1,'descend')
Ysrt3x = sort(Asrt1,2)
Ysrt4x = sort(Asrt1,2,'descend')

fprintf('\n');
disp '★ 要素ごとの数学関数'
Ax1 = [
		     1.0,      2.0,      3.0,    4.0 ;
		    pi/4,     pi/2, 3.0*pi/4,     pi ;
		5.0*pi/4, 3.0*pi/2, 7.0*pi/4, 2.0*pi ]
Yx1 = exp(Ax1)
Yx2 = log(Yx1)
Yx3 = log10(Ax1)
Yx4 = sin(Ax1)
Yx5 = cos(Ax1)
Yx6 = tan(Ax1)
Yx7 = tanh(Ax1)
Yx8 = sqrt(Ax1)
Yx9 = sign(Ax1)
Yx10 = abs(Yx5)

fprintf('\n');
disp '★ 行列間のコピー操作関連の関数'
Fx = [
		10, 20, 30, 40, 50, 60;
		70, 80, 90, 10, 11, 12;
		13, 14, 15, 16, 17, 18;
		19, 20, 21, 22, 23, 24;
		25, 26, 27, 28, 29, 30;
		31, 32, 33, 34, 35, 36;
		37, 38, 39, 40, 41, 42
]
Acpy1(1:10,1:10) = 0;
Acpy1(5:9, 7:8) = Fx(2:6, 3:4)

fprintf('\n★★★★★★★ シフト関連の関数\n');
Gx1 = [Fx(5:end,:);zeros(4,6)]
Gx2 = [zeros(2,6);Fx(1:end-2,:)]
Gx3 = [Fx(:,5:end) zeros(7,4)]
Gx4 = [zeros(7,4) Fx(:,1:end-4)]

fprintf('\n');
disp '★ ノルム関連の関数(行列版)'
Ax1 = [
	     1.0,      2.0,      3.0,    4.0 ;
	    pi/4,     pi/2, 3.0*pi/4,     pi ; 
	5.0*pi/4, 3.0*pi/2, 7.0*pi/4, 2.0*pi 
]
fprintf('norm(Ax1) = %.15e\n', norm(Ax1));
fprintf('norm(Ax1, 1) = %.15e\n',norm(Ax1, 1)); 
fprintf('norm(Ax1, Inf) = %.15e\n', norm(Ax1, Inf));
Acmpx2 = [
  1 + 1j,  3 + 4j,  3 - 4j ;
 -1 + 1j, -3 + 4j, -3 - 4j
]
fprintf('norm(Acmpx2) = %.15e\n', norm(Acmpx2));
fprintf('norm(Acmpx2, 1) = %.15e\n', norm(Acmpx2, 1));
fprintf('norm(Acmpx2, Inf) = %.15e\n\n', norm(Acmpx2, Inf));

disp '★ ノルム関連の関数(ベクトル版)'
k1 = [
  2.000 ;
  5.000 ;
 -9.000 ;
  4.000 ;
  7.000 ;
 -1.000 ;
  6.000
]
fprintf('norm(k1) = %.15e\n', norm(k1));
fprintf('norm(k1, 1) = %.15e\n', norm(k1, 1));
fprintf('norm(k1, Inf) = %.15e\n', norm(k1, Inf));
k1cmpx = sqrt(-k1)
fprintf('norm(k1cmpx) = %.15e\n', norm(k1cmpx));
fprintf('norm(k1cmpx, 1) = %.15e\n', norm(k1cmpx, 1));
fprintf('norm(k1cmpx, Inf) = %.15e\n\n', norm(k1cmpx, Inf));

fprintf('\n★★★★★★★ 三角行列操作関連の関数\n');
Fx7 = triu(Fx)
triu(Fx,2)
Fxtri = triu(Fx,1)
Fx7 = tril(Fx)
tril(Fx,-2)
Fxtri2 = tril(Fx,-1)

disp '★ LU分解関連の関数'
A = [
	10, -7,  0 ;
	-3,  2,  6 ;
	 5, -1,  5
]
[L, U, P] = lu(A)
Ax = [
	 5,  6,  7 ;
	 8,  9,  0 ;
	 1,  2,  3
]
[L, U] = lu(Ax)
Acomp1 = [
	4 + 6i,  1 - 3i,  5 + 2i ;
	8 - 5i, -7 - 6i,  7 - 1i ;
	9 + 9i, -7 - 5i, -5 - 3i
]
[L, U, P] = lu(Acomp1)

fprintf('\n');
disp '★ 行列式det関連の関数'
Adet1 = [1 -2 4; -5 2 0; 1 0 3]
det(Adet1)
det(A)
det(Ax)
det(Acomp1)

fprintf('\n');
fprintf('\n★★★★★★★ Householder行列関連の関数\n');
vhld1 = [9;3;0]
Hbase = eye(3)-2*(vhld1*vhld1')/(vhld1'*vhld1)
Hhld1 = blkdiag(1,Hbase(1:2,1:2))
Hhld1x = Hhld1;
Hhld1 = blkdiag(eye(2),Hbase(1,1))
Hhld1x

disp '★ QR分解関連の関数'
Aqr1 = magic(5)
[Qqr1, Rqr1] = qr(Aqr1)
fprintf('norm(Aqr1 - Qqr1*Rqr1) = %.15e\n\n', norm(Aqr1 - Qqr1*Rqr1) );
Aqr2 = [
	12, -51,   4, 39;
	 6, 167, -68, 22;
	-4,  24, -41  11;
]
[Qqr2, Rqr2] = qr(Aqr2)
[Qx2, Rx2] = qr(Aqr2')

%ArcsMatrixでの複素数QR分解の結果(正方行列)
Acomp1
[Qqr3_, Rqr3_] = qr(Acomp1)
Qqr3 = [
  -0.414 -  0.000i,   0.165 -  0.101i,   0.888 +  0.051i ;
  -0.016 +  0.542i,  -0.751 -  0.064i,   0.104 +  0.356i ;
  -0.717 +  0.143i,  -0.001 +  0.628i,  -0.259 -  0.064i
];
Rqr3 = [
  -9.656 - 14.483i,   0.749 +  9.719i,   0.430 -  1.737i ;
   0.000 +  0.000i,   2.984 +  8.067i,  -6.449 +  5.182i ;
   0.000 +  0.000i,   0.000 +  0.000i,   6.401 -  0.623i
];
% MATLABに準拠させるための等価変換
D  = diag(1./sign(diag(Rqr3)));
Di = diag(sign(diag(Rqr3)));
Qqr3 = Qqr3*Di;
Rqr3 = D*Rqr3;

%ArcsMatrixでの複素数QR分解の結果(横長行列)
Acmpx2
[Qqr4_, Rqr4_] = qr(Acmpx2)
Qqr4 = [
  -0.707 +  0.000i,   0.000 -  0.707i ;
   0.000 -  0.707i,  -0.707 -  0.000i 
];
Rqr4 = [
  -1.414 -  1.414i,  -4.950 -  4.950i,   0.707 +  0.707i, ;
   0.000 +  0.000i,  -0.707 -  0.707i,   4.950 +  4.950i
];
% MATLABに準拠させるための等価変換
D  = diag(1./sign(diag(Rqr4)));
Di = diag(sign(diag(Rqr4)));
Qqr4 = Qqr4*Di;
Rqr4 = D*Rqr4;

%ArcsMatrixでの複素数QR分解の結果(縦長行列)
Acmpx2t = Acmpx2'
[Qqr5_, Rqr5_] = qr(Acmpx2t)
Qqr5 = [
  -0.196 +  0.000i,  -0.199 +  0.041i,   0.067 +  0.957i ;
  -0.686 +  0.098i,  -0.663 +  0.040i,  -0.020 -  0.279i ;
   0.098 -  0.686i,  -0.144 +  0.705i,  -0.003 -  0.040i 
];
Rqr5 = [
  -5.099 +  5.099i,  -1.177 +  1.569i ;
  -0.000 -  0.000i,   5.239 +  4.551i ;
  -0.000 -  0.000i,   0.000 -  0.000i 
];
% MATLABに準拠させるための等価変換
% しかし、Qが補正できないので今後の課題
%{
D  = diag(1./sign(diag(Rqr5)));
Di = diag(sign(diag(Rqr5)));
D = [D ; [0, 0]];
D = [D [0 ; 0; 1]]
Di = [Di ; [0, 0]];
Di = [Di [0 ; 0; -1]]
Q = Qqr5*Di
R = D*Rqr5
%}

% ↓実装確認用の残骸↓
Aqr9 = [
	0, 0, 0 ;
	1, 0, 0 ;
	0, 1, 0 ];
A = Acomp1
[Q,R] = qr(A)
[m,n]=size(A);
shouldpermut=false;
isrealA = isreal(A);
notreal = ~all(isrealA(:));
Q = eye(m);
R=A;
P=eye(n);
cols=1:n;
numloop=(m*(m<n)+n*(m>=n));
for k=1:numloop
	col=k;
	if shouldpermut
		%nor2 = sumsq(R(k:m,k:n),1);
		nor2 = sum( R(k:m,k:n).^2 );
		[~,kk] = max(nor2);
		kn = (k:n);
		col = kn(kk);
	end
	a = R(k:m,col);
	if notreal
		alpha = -exp( angle(a(1))*1i )*sqrt(a'*a);
	else
		alpha = sqrt(a'*a);
	end
	e = eye(m-k+1,1)*alpha;
	u = a - e;
	sumsqu = u'*u;
	if sumsqu~=0
		v = u/sumsqu^.5;
	else
		v = u;
	end
	Qk=[eye(k-1) zeros(k-1,m-k+1);zeros(m-k+1,k-1) eye(m-k+1) - 2*v*v'];
	R=Qk*R;
	if col~=k
		Rt=R(:,k);
		R(:,k)=R(:,col);
		R(:,col)=Rt;
		ct=cols(k);
		cols(k)=cols(col);
		cols(col)=ct;
	end
	Q = Q*Qk';
end
Q
R
P = P(:,cols);

%return;	% スクリプトをココで中断

fprintf('\n');
disp '★ SVD特異値分解関連の関数'
As1 = [
	1, 2 ;
	3, 4 ;
	5, 6 ;
	7, 8
]
[Us1, Ss1, Vs1] = svd(As1)
[Us2, Ss2, Vs2] = svd(As1')

% SVDのQR分解部分のデバッグ(Aが横長の場合)
%{
U = eye(2);
V = eye(4);
S = As1';
for l = 1:5
	[Qn, Snm] = qr(S');
	S = Snm';
	[Qm, S] = qr(S);
	
	U = U*Qm;
	V = V*Qn;
end
%}

As2 = [
	 2,  0,  2 ;
	 0,  1,  0 ;
	 0,  0,  0
]
[Us3, Ss3, Vs3] = svd(As2)

As2 = [
	 1,  1,  3,
	-5,  6, -3, 
	 7, -2,  9
]
[Us3, Ss3, Vs3] = svd(As2)

% 複素SVD。特異ベクトルの位相に依存しない特異値と復元誤差を比較
[Us4, Ss4, Vs4] = svd(Acomp1)
Us4*Ss4*Vs4'
fprintf('||Acomp1 - Us4*Ss4*Vs4^H||_F = %.15e\n',norm(Acomp1-Us4*Ss4*Vs4','fro'));

[Us5, Ss5, Vs5] = svd(Acmpx2)
Us5*Ss5*Vs5'
fprintf('||Acmpx2 - Us5*Ss5*Vs5^H||_F = %.15e\n',norm(Acmpx2-Us5*Ss5*Vs5','fro'));

Acomp2 = [
	7.0000 + 8.0000i,   5.0000 + 2.0000i,   7.0000 + 5.0000i,   1.0000 + 6.0000i,   1.0000 + 5.0000i ;
	5.0000 + 7.0000i,   1.0000 + 6.0000i,   1.0000 + 9.0000i,   5.0000 + 8.0000i,   8.0000 + 4.0000i ]
[Us6, Ss6, Vs6] = svd(Acomp2)
Us6*Ss6*Vs6'
fprintf('||Acomp2 - Us6*Ss6*Vs6^H||_F = %.15e\n',norm(Acomp2-Us6*Ss6*Vs6','fro'));

As7 = [10 0 0;0 2 1;0 1 2]
[Us7,Ss7,Vs7] = svd(As7);
Ss7
Us7*Ss7*Vs7'
As8 = complex([2 0;0 1])
[Us8,Ss8,Vs8] = svd(As8)
Us8*Ss8*Vs8'

disp '★ 階数関連の関数'
Arank1 = [3 2 4; -1 1 2; 9 5 10]
rankA1 = rank(Arank1)
Arank2 = [10 0 0 0; 0 25 0 0; 0 0 34 0; 0 0 0 1e-15]
rankA2 = rank(Arank2)

fprintf('\n');
disp '★ コレスキー分解関連の関数'
Achol1 = [
	 7, -2,  9 ;
	-2,  6, -3 ;
	 9, -3,  3
]
[Lldl1, Dldl1] = ldl(Achol1)
Acomp3 = [
	4.0 + 6.0i,  1.0 - 3.0i,  5.0 + 2.0i ;
	1.0 - 3.0i, -7.0 - 6.0i,  7.0 - 1.0i ;
	5.0 + 2.0i,  7.0 - 1.0i, -5.0 - 3.0i ]
%[Lldl2, Dldl2] = ldl(Acomp3)	% 複素数のLDL分解はMATLABでは非対応
% chol(Achol1);  % 非正定値行列のため分解不能
Achol2 = [
    2.3370   -0.0127   -0.6299 ;
   -0.0127    2.3370   -0.0127 ;
   -0.6299   -0.0127    2.3370 ]
Rchol1 = chol(Achol2)

fprintf('\n');
disp '★ 線形方程式関連の関数'
Aslv1 = [
	1,  1,  1 ;
	2,  3, -2 ;
	3, -1,  1 ]
bslv1 = [
	9 ;
	5 ;
	7 ]
xslv1 = linsolve(Aslv1, bslv1)
Bslv2 = [
	9,  2,  7 ;
	5,  6, -7 ;
	7, -3,  5 ]
Xslv2 = linsolve(Aslv1, Bslv2)
Aslv3 = [
	1,  1,  1 ;
	2,  3, -2 ;
	3, -1,  1 ;
	7,  5,  4 ]
bslv3 = [
	9 ;
	5 ;
	7 ;
	3 ]
xslv3 = linsolve(Aslv3, bslv3)
Bslv4 = [
	9,  2,  7 ;
	5,  6, -7 ;
	7, -3,  5 ;
	3,  1,  2 ]
Xslv4 = linsolve(Aslv3, Bslv4)
% 劣決定系。基本解は末尾に_basicを付け、最小ノルム解をC++版と同名で表示
xslv5_basic = linsolve(Aslv3', bslv1)
xslv5 = lsqminnorm(Aslv3', bslv1)
fprintf('||Ax - b|| = %.15e\n',norm(Aslv3'*xslv5-bslv1));
fprintf('||x|| (basic, min) = %.15e, %.15e\n',norm(xslv5_basic),norm(xslv5));

Xslv6_basic = linsolve(Aslv3', Bslv4')
Xslv6 = lsqminnorm(Aslv3', Bslv4')
fprintf('||AX - B|| = %.15e\n',norm(Aslv3'*Xslv6-Bslv4'));
fprintf('||X||_F (basic, min) = %.15e, %.15e\n',norm(Xslv6_basic,'fro'),norm(Xslv6,'fro'));

Aslv7 = [
	3, 1 ;
	4, 1,
	5, 9
]
Bslv7 = [
	2, 7,
	1, 8
]
% XA = B は A'X' = B' に変換し、解を転置して戻す
Xslv7_basic = linsolve(Aslv7', Bslv7')'
Xslv7 = lsqminnorm(Aslv7', Bslv7')'
fprintf('||XA - B|| = %.15e\n',norm(Xslv7*Aslv7-Bslv7));
fprintf('||X||_F (basic, min) = %.15e, %.15e\n',norm(Xslv7_basic,'fro'),norm(Xslv7,'fro'));

fprintf('\n');
fprintf('\n★★★★★★★ 線形最小二乗法関連の関数(linsolveの応用)\n');
tlsq1 = [0;0.3;0.8;1.1;1.6;2.3]
ylsq1 = [0.82;0.72;0.63;0.60;0.55;0.50]
Alsq1 = [ones(6,1) exp(-tlsq1)]
xlsq1 = Alsq1\ylsq1
fprintf('||Ax - y|| = %.15e\n',norm(Alsq1*xlsq1-ylsq1));

disp '★ 逆行列関連の関数'
Ainv1 = [1 0 2; -1 5 0; 0 3 -9]
Yinv1 = inv(Ainv1)
Yinv3 = inv(Acomp1)
Yinv4 = pinv(Aslv3)
Yinv5 = pinv(Aslv3')

fprintf('\n');
disp '★ Hessenberg分解関連の関数'
Asch1 = [
 -149    -50   -154 ;
  537    180    546 ;
  -27     -9    -25 ]
[Phes1, Hhes1] = hess(Asch1)
[Phes2, Hhes2] = hess(Aqr1)
[Phes3, Hhes3] = hess(Acomp1)
% ↓実装確認用の残骸↓
%{
%A = Asch1;
%A = Aqr1
A = Acomp1
%A = rand(4)
%A(2,1) = 0
Aiscomplex = ~isreal(A);
[n,m] = size(A);
I = eye(n);
P = I;
H = A;
u = zeros(n,1)
for k=1:n-2
	k
	r = [H(k+1:n,k); zeros(k,1)]
	if Aiscomplex
		u(1) = -exp(angle(r(1))*1i)*sqrt(r'*r)
	else
		if r(1) == 0
			u(1) = -sqrt(r'*r);
		else
			u(1) = -sign(r(1))*sqrt(r'*r);
		end
	end
	v = r - u
	v = v/sqrt(v'*v);
	vv = v*v';
	I_2vv = I - 2*v*v';
	W = [
		eye(k),       zeros(k,n-k)      ;
		zeros(n-k,k), I_2vv(1:n-k,1:n-k) ]
	H = W*H*W';
	P = P*W';
end
P
H
norm(Acomp1 - P*H*P')
%}

fprintf('\n');
disp '★ Schur分解関連の関数'
[Usch1, Tsch1] = schur(Asch1)
%[Usch2, Tsch2] = schur(Acomp1)
%[Usch3, Tsch3] = schur(magic(4))
%UTU = Usch3*Tsch3*Usch3'
Asch2 = [
	 4, -8,  1;
	 1, -5,  1;
	-9,  8, -6
]
[Usch2, Tsch2] = schur(Asch2, 'complex')
Asch3 = [
	 1,  2,  3 ;
	-5,  9, -1 ;
	 2,  6,  8
]
[Usch2, Tsch2] = schur(Asch3, 'complex')
Asch4 = [
	-1,  2,  3 ;
	 0, -1,  7 ;
	-2,  2, -5
]
[Usch4, Tsch4] = schur(Asch4, 'complex')
% ↓実装確認用の残骸↓
%{
A = Asch3
[n, m] = size(A);
[P, H] = hess(A);
k = n;
U = P
S = H
tol = 1e-14;
while k > 1
	k = nnz(diag(S,-1)) + 1
	if k > 1
		a = ( S(k-1,k-1)+S(k,k) + sqrt( (S(k-1,k-1) + S(k,k))^2 - 4*(S(k-1,k-1)*S(k,k) - S(k-1,k) コレ→* S(k,k-1)) ) )/2
		disp 'a*I = '
		a*eye(k)
		W = S(1:k,1:k) - a*eye(k)
		[Q R] = qr(W);
		Q
		V = [               Q, zeros(k-1+1,n-k) ;
		     zeros(n-k,k-1+1),         eye(n-k) ]
		U = U*V
		S = V'*S*V;
		Z = 1 - tril(abs(S) < tol, -1)
		S = S.*Z
	end
end
U
S
U*S*U'
%}

fprintf('\n');
disp '★ 固有値関連の関数'
Aeig1 = gallery("lehmer",4)
veig1 = eig(Aeig1)
Aeig2 = gallery("circul",3)
veig2 = eig(Aeig2)
Aeig3 = [3 1 0; 0 3 1; 0 0 3]
veig3 = eig(Aeig3)
Aeig4 = [-3, -4,  2; -7,  1, -5; 6, -7,  3]
veig4 = eig(Aeig4)
Aeig5 = [10,  -8,   5; -8,   9,   6; -1, -10,   7]
veig5 = eig(Aeig5)
[Veig1, Deig1] = eig(Aeig1)
[Veig2, Deig2] = eig(Aeig2)
[Veig2, Deig2] = eig(Aeig3)

% ↓実装確認用の残骸↓
%{
A = Aeig3;
[m, n]=size(A);
I = eye(n);
[U, S] = schur(A,'complex');
l = diag(S);
V = zeros(n);
for k = 1:n
	(A - l(k)*I)'
	[Q,~] = qr( (A - l(k)*I)' );
	Q
	V(:,k) = Q(:,n);
end
V
D = diag(l)
ll_AV_VD_ll = norm(A*V - V*D)
%}

fprintf('\n');
disp '★ その他の「積」関連の関数'
Lkrn1 = [1,2;3,4];
Rkrn1 = [0,5;6,7];
Ykrn1 =  kron(Lkrn1, Rkrn1)	% クロネッカー積
Lkrn2 = [
	1,  1,  1 ;
	2,  3, -2 ;
	3, -1,  1
];
Rkrn2 = [
	1, 2;
	3, 4;
	5, 6;
	7, 8
];
Ykrn2 = kron(Lkrn2, Rkrn2)
Ykrn2 = kron(Rkrn2, Lkrn2)
Ykrn2x = kron(Lkrn2,Rkrn2)
acrs1 = [4;-2;1];
bcrs1 = [1;-1;3];
ycrs1 = cross(acrs1,bcrs1)
Acrs2 = [13 14 5 15 15;14 10 9 3 8;2 2 15 15 13];
Bcrs2 = [4 20 1 17 10;11 24 22 19 17;23 17 24 19 5];
Ycrs2 = cross(Acrs2,Bcrs2,1)
Ycrs2x = cross(Acrs2,Bcrs2,1)

fprintf('\n★★★★★★★ vec作用素関連の関数\n');
Rkrn2
yvec1 = Rkrn2(:)
yvec1x = Rkrn2(:)
Yvec2 = reshape(yvec1,4,2)
Yvec2x = reshape(yvec1x,4,2)
Akrn1 = [7 1;5 2];
reshape(Akrn1*Lkrn1*Rkrn1,[],1) - kron(Rkrn1',Akrn1)*Lkrn1(:)

fprintf('\n');
disp '★ 行列指数関数'
Aexp1 = [
	1,  1,  0 ;
	0,  0,  2 ;
	0,  0, -1 ];
Yexp1 = expm(Aexp1)
format longE
Yexp1 = expm(Aexp1)
format longE
Yexp2x = expm(Lkrn2)

fprintf('\n');
disp '★ 統計処理関数'
Ast1 = [
		0, 1, 1;
		2, 3, 2;
		1, 3, 2;
		4, 2, 2];
yst1 = mean(Ast1)
yst2 = mean(Ast1, 2)
meanAst1 = mean(mean(Ast1))
Amed1 = [1 4;3 2;5 8]
ymed1 = median(Amed1,1)
ymed2 = median(Amed1,2)
medianAmed1 = median(Amed1(:))
Amed2 = 7;
medianAmed2 = median(Amed2)
ymed1x = median(Amed1,1)
ymed2x = median(Amed1,2)
medianAmed1x = median(Amed1(:))
medianAmed2x = median(Amed2)
Ast2 = [4 -2 1; 9 5 7];
yst3 = var(Ast2)
yst4 = var(Ast2, 0 , 2)
varyst3 = var(yst3)
varyst4 = var(yst4)
varAst2 = var(Ast2, 0 , 'All')
Ast3 = [6 4 23 -3; 9 -10 4 11; 2 8 -5 1];
yst5 = std(Ast3)
yst6 = std(Ast3, 0, 2)
varyst5 = std(yst5, 0, 'All')
varyst6 = std(yst6, 0, 'All')
varAst3 = std(Ast3, 0, 'All')

fprintf('\n');
disp '★ その他の行列関連関数'
vhkl1 = [1;2;3;4];
Yhkl1 = hankel(vhkl1)
Yhkl1x = hankel(vhkl1)
fprintf('\n★★★★★★★ 多項式関連の関数\n');
vpol1 = rot90([1, 2, 3], 2)
vcoef1 = poly(vpol1)
vpol2 = rot90([2.0 + 1.0i, 3.0 + 2.0i], 2)
vcoef2 = poly(vpol2)
vpol3 = rot90([11.6219 + 0.0i, -0.3110 + 2.6704i, -0.3110 - 2.6704i], 2)
vcoef3 = poly(vpol3)

fprintf('\n★★★★★★★ MATファイルへの保存 (MATLAB Level 4)\n');
Aexp1
Yexp2x
Acmpx2
% C++版のsave_test.matを上書きしないように別名で保存
save('save_test_m.mat','Aexp1','Yexp2x','Acmpx2','-v4');

fprintf('\n★★★★★★★ std::variantを使った例1\n');
Avrt1 = [1 1 1; 1 -1 0; 0 1 -1]
xvrt1 = [2;3;4]
yvrt1 = Avrt1*xvrt1
fprintf('\n★★★★★★★ std::variantを使った例2\n');
Vvrt = 3.14*ones(2)
Vvrt = 2.71*ones(3)
Vvrt = 1.68*ones(4)
fprintf('\n★★★★★★★ std::anyを使った例1\n');
Vany = 3.14*ones(2)

% OfflineFunction.ccのArcsMatCheckと同じ順番で検証し、結果をdiaryに記録
arcsFailed = arcsMatCheck();
diary off;
if arcsFailed > 0
	error('ArcsMatrixCheck:Failed','ArcsMat: %d failed',arcsFailed);
end

function failed = arcsMatCheck()
	fprintf('\n★★★★★★★ 行列演算の自動検証\n');
	total = 0;
	failed = 0;
	tol = 1e-10;

	% 出力先を1で初期化してから全要素を更新
	I = eye(2);
	Y = ones(2);
	Y(:,:) = diag([1;1]);
	check('diag',Y,I);
	Y = ones(2);
	Y(:,:) = triu(I);
	check('gettriup',Y,I);
	Y = ones(2);
	Y(:,:) = tril(I);
	check('gettrilo',Y,I);

	% 1×1行列と標本数1の統計量
	a1 = 5;
	[P1,H1] = hess(a1);
	check('Hessenberg (1x1)',P1*H1*P1',a1);
	check('eig (1x1)',eig(a1),5);
	check('var (1x1)',var(a1),0);
	check('varcolumn (1x1)',var(a1,0,1),0);
	check('varrow (1x1)',var(a1,0,2),0);
	check('stdev (1x1)',std(a1),0);

	% 行交換と微小ピボット
	A = [1 2;3 5];
	[L,U,P] = lu(A);
	check('LUP: PA = LU',L*U,P*A);
	tiny = 1e-15*[1 1;1 2];
	[L,U,P] = lu(tiny);
	check('LUP: PA = LU (1e-15)',L*U,P*tiny);
	check('det (1e-15)',det(tiny),1e-30);
	check('inv: AA^-1 = I',A*inv(A),I);
	check('inv (1e-15)',tiny*inv(tiny),I);
	B = [1 2;4 3];
	check('linsolve: AX = B',A*(A\B),B);

	tallA = [1 2;3 1;2 4];
	[Q,R] = qr(tallA);
	check('QR: A = QR',Q*R,tallA);
	check('QR: Q^H Q = I',Q'*Q,eye(3));
	[Us,S,Vs] = svd(tallA);
	check('SVD: A = USV^H',Us*S*Vs',tallA);
	checkSVD('Ss4', [
		4.0+6.0i, 1.0-3.0i, 5.0+2.0i;
		8.0-5.0i, -7.0-6.0i, 7.0-1.0i;
		9.0+9.0i, -7.0-5.0i, -5.0-3.0i
	]);
	checkSVD('Ss5', [
		1.0+1.0i, 3.0+4.0i, 3.0-4.0i;
		-1.0+1.0i, -3.0+4.0i, -3.0-4.0i
	]);
	checkSVD('Ss6', [
		7.0+8.0i, 5.0+2.0i, 7.0+5.0i, 1.0+6.0i, 1.0+5.0i;
		5.0+7.0i, 1.0+6.0i, 1.0+9.0i, 5.0+8.0i, 8.0+4.0i
	]);
	checkSVD('unsorted', [
		0.0, 0.0, 0.0;
		0.0, 0.0-2.0i, 0.0;
		0.0, 0.0, -3.0+4.0i;
		0.0, 0.0, 0.0
	]);


	% ランク落ち行列の疑似逆行列
	F = [1 2;2 4;3 6];
	G = pinv(F);
	check('pinv: AA+A = A',F*G*F,F);
	check('pinv: A+AA+ = A+',G*F*G,G);
	check('pinv: (AA+)^H = AA+',(F*G)',F*G);
	check('pinv: (A+A)^H = A+A',(G*F)',G*F);
	check('pinv (wide)',pinv(F'),G');

	% 複素数の最小ノルム解と正定値エルミート行列
	W = [1 1i];
	b = 1i;
	check('linsolve: Ax = b (complex)',W*lsqminnorm(W,b),b);
	H = [2 1i;-1i 2];
	[Lh,D] = ldl(H);
	check('LDL: A = LDL^H',Lh*D*Lh',H);
	Rh = chol(H);
	check('Cholesky: A = R^H R',Rh'*Rh,H);
	Rt = chol(tiny);
	check('Cholesky: tiny',Rt'*Rt,tiny);
	check('Cholesky: 1x1',chol(a1),sqrt(5));

	% 固有値の順序に依存しない検証
	block = [1 0 0;0 2 1;0 1 2];
	[Z,T] = schur(block);
	check('Schur: A = UTU^H',Z*T*Z',block);
	check('Schur: triangular',T,triu(T));
	e = eig(block);
	check('eig: trace',sum(e),5);
	check('eig: second coefficient',e(1)*e(2)+e(2)*e(3)+e(3)*e(1),7);
	check('eig: determinant',prod(e),3);
	[V,E] = eig(H);
	check('eigvec: AV = VD',H*V,V*E);
	check('eigvec: normalized columns',diag(V'*V),ones(2,1));

	check('sqrt: real input',sqrt(-[4;-9]),[2i;3]);
	% 負の実軸の下側の極限は上側の複素共役
	check('sqrt: negative zero',conj(sqrt(-4)),-2i);
	v = [1i;-1i];
	check('var (complex)',var(v),2);
	check('varcolumn (complex)',var(v,0,1),2);
	check('varrow (complex)',var(v',0,2),2);
	check('stdev (complex)',std(v),sqrt(2));
	fprintf('ArcsMat: %d passed, %d failed\n',total-failed,failed);

	function checkSVD(label,inputMatrix)
		[left,sigma,right] = svd(inputMatrix);
		values = diag(sigma);
		check([label ' real'],max(abs(imag(values))),0);
		check([label ' nonnegative'],max([0;-real(values)]),0);
		check([label ' descending'],max([0;diff(real(values))]),0);
		check([label ' reconstruction'],left*sigma*right',inputMatrix);
	end

	% 最大絶対値で正規化し、期待値が零行列のときだけ絶対誤差を使用
	function check(name,actual,expected)
		total = total + 1;
		err = NaN;
		if isequal(size(actual),size(expected)) && all(isfinite(actual(:))) && all(isfinite(expected(:)))
			err = max(abs(actual(:)-expected(:)));
			scale = max(abs(expected(:)));
			if scale > 0
				err = err/scale;
			end
		end
		if ~isfinite(err) || err > tol
			failed = failed + 1;
			fprintf('[FAIL] %s  error=%.15e  tol=%.15e\n',name,err,tol);
		else
			fprintf('[PASS] %s\n',name);
		end
	end
end

