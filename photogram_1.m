%第一張圖10167BW
n=16;
u=6;

%先1後2
A = readmatrix('A.csv');
W= readmatrix('W.csv');
x=inv(transpose(A)*A)*transpose(A)*W;
v=A*x-W;
sigma=sqrt((transpose(v)*v)/(n-u)); %單位權中誤差
Q=sqrt(inv(transpose(A)*A)*sigma*sigma);
test=A*x;

%a1~a3/b1~b3
a_1=(-x(2))/(x(1)*x(5)-x(2)*x(4));
a_2=x(5)/(x(1)*x(5)-x(2)*x(4));
a_3=(x(2)*x(6)-x(3)*x(5))/(x(1)*x(5)-x(2)*x(4));
b_1=(-x(1))/(x(2)*x(4)-x(1)*x(5));
b_2=x(4)/(x(2)*x(4)-x(1)*x(5));
b_3=(x(1)*x(6)-x(3)*x(4))/(x(2)*x(6)-x(3)*x(5));

syms a1 a2 a3 b1 b2 b3
% 定義聯立方程 A1 到 B3
A1 = -a2/(a1*b2 - a2*b1);
A2 = b2/(a1*b2 - a2*b1);
A3 = (a1*b3 - a3*b1) / (a1*b2 - a2*b1);
B1 = -a1/(a1*b2 - a2*b1);
B2 = a1/(a1*b2 - a2*b1);
B3 = (a1*b3 - a3*b1) / (a1*b2 - a2*b1);

%誤差傳播
sig_a1=sqrt(((diff(A1,a1)^2)*Q(1,1)^2)+(diff(A1,a2)^2)*Q(2,2)^2+(diff(A1,b1)^2)*Q(4,4)^2+(diff(A1,b2)^2)*Q(5,5)^2);
sig_a2=sqrt(((diff(A2,a1)^2)*Q(1,1)^2)+(diff(A2,a2)^2)*Q(2,2)^2+(diff(A2,b1)^2)*Q(4,4)^2+(diff(A2,b2)^2)*Q(5,5)^2);
sig_a3=sqrt(((diff(A3,a1)^2)*Q(1,1)^2)+(diff(A3,a2)^2)*Q(2,2)^2+(diff(A3,a3)^2)*Q(3,3)^2+(diff(A3,b1)^2)*Q(4,4)^2+(diff(A3,b2)^2)*Q(5,5)^2)+(diff(A3,b3)^2)*Q(6,6)^2;
sig_b1=sqrt(((diff(B1,a1)^2)*Q(1,1)^2)+(diff(B1,a2)^2)*Q(2,2)^2+(diff(B1,b1)^2)*Q(4,4)^2+(diff(B1,b2)^2)*Q(5,5)^2);
sig_b2=sqrt(((diff(B2,a1)^2)*Q(1,1)^2)+(diff(B2,a2)^2)*Q(2,2)^2+(diff(B2,b1)^2)*Q(4,4)^2+(diff(B2,b2)^2)*Q(5,5)^2);
sig_b3=sqrt(((diff(B3,a1)^2)*Q(1,1)^2)+(diff(B3,a2)^2)*Q(2,2)^2+(diff(B3,a3)^2)*Q(3,3)^2+(diff(B3,b1)^2)*Q(4,4)^2+(diff(B3,b2)^2)*Q(5,5)^2)+(diff(B3,b3)^2)*Q(6,6)^2;

sig_a1 = double(subs(sig_a1, [a1 a2 b1 b2], [a_1 a_2 b_1 b_2]));
sig_a2 = double(subs(sig_a2, [a1 a2 b1 b2], [a_1 a_2 b_1 b_2]));
sig_a3 = double(subs(sig_a3, [a1 a2 a3 b1 b2 b3], [a_1 a_2 a_3 b_1 b_2 b_3]));
sig_b1 = double(subs(sig_b1, [a1 a2 b1 b2], [a_1 a_2 b_1 b_2]));
sig_b2 = double(subs(sig_b2, [a1 a2 b1 b2], [a_1 a_2 b_1 b_2]));
sig_b3 = double(subs(sig_b3, [a1 a2 a3 b1 b2 b3], [a_1 a_2 a_3 b_1 b_2 b_3]));



fprintf('10167BW_(r,c)->(x,y)\n');
fprintf('n: %d\n', n);
fprintf('u: %d\n', u);
fprintf('df: %d\n', n-u);
disp('觀測值矩陣:');
disp(W);
disp('改正數:');
disp(v);
disp('最或是值:');
disp(W+v);
disp('單位權中誤差:');
disp(sigma);
disp('未知數:');
disp(x);

%輸出a1~b3中誤差
fprintf('後驗中誤差');
fprintf('\n');
fprintf('a1中誤差:%.4f',sig_a1);
fprintf('\n');
fprintf('a2中誤差:%.4f',sig_a2);
fprintf('\n');
fprintf('a3中誤差:%.4f',sig_a3);
fprintf('\n');
fprintf('b1中誤差:%.4f',sig_b1);
fprintf('\n');
fprintf('b2中誤差:%.4f',sig_b2);
fprintf('\n');
fprintf('b3中誤差:%.4f',sig_b3);
fprintf('\n');


%先2後1
A2= readmatrix('A2.csv');
W2=readmatrix('W2.csv');
x=inv(transpose(A2)*A2)*transpose(A2)*W2;
v=A2*x-W2;
sigma=sqrt((transpose(v)*v)/(n-u));
Q=sqrt(inv(transpose(A2)*A2)*sigma*sigma);

%a1~a3/b1~b3
a_1=(-x(2))/(x(1)*x(5)-x(2)*x(4));
a_2=x(5)/(x(1)*x(5)-x(2)*x(4));
a_3=(x(2)*x(6)-x(3)*x(5))/(x(1)*x(5)-x(2)*x(4));
b_1=(-x(1))/(x(2)*x(4)-x(1)*x(5));
b_2=x(4)/(x(2)*x(4)-x(1)*x(5));
b_3=(x(1)*x(6)-x(3)*x(4))/(x(2)*x(6)-x(3)*x(5));

syms a1 a2 a3 b1 b2 b3
% 定義聯立方程 A1 到 B3
A1 = -a2/(a1*b2 - a2*b1);
A2 = b2/(a1*b2 - a2*b1);
A3 = (a1*b3 - a3*b1) / (a1*b2 - a2*b1);
B1 = -a1/(a1*b2 - a2*b1);
B2 = a1/(a1*b2 - a2*b1);
B3 = (a1*b3 - a3*b1) / (a1*b2 - a2*b1);

%誤差傳播
sig_a1=sqrt(((diff(A1,a1)^2)*Q(1,1)^2)+(diff(A1,a2)^2)*Q(2,2)^2+(diff(A1,b1)^2)*Q(4,4)^2+(diff(A1,b2)^2)*Q(5,5)^2);
sig_a2=sqrt(((diff(A2,a1)^2)*Q(1,1)^2)+(diff(A2,a2)^2)*Q(2,2)^2+(diff(A2,b1)^2)*Q(4,4)^2+(diff(A2,b2)^2)*Q(5,5)^2);
sig_a3=sqrt(((diff(A3,a1)^2)*Q(1,1)^2)+(diff(A3,a2)^2)*Q(2,2)^2+(diff(A3,a3)^2)*Q(3,3)^2+(diff(A3,b1)^2)*Q(4,4)^2+(diff(A3,b2)^2)*Q(5,5)^2)+(diff(A3,b3)^2)*Q(6,6)^2;
sig_b1=sqrt(((diff(B1,a1)^2)*Q(1,1)^2)+(diff(B1,a2)^2)*Q(2,2)^2+(diff(B1,b1)^2)*Q(4,4)^2+(diff(B1,b2)^2)*Q(5,5)^2);
sig_b2=sqrt(((diff(B2,a1)^2)*Q(1,1)^2)+(diff(B2,a2)^2)*Q(2,2)^2+(diff(B2,b1)^2)*Q(4,4)^2+(diff(B2,b2)^2)*Q(5,5)^2);
sig_b3=sqrt(((diff(B3,a1)^2)*Q(1,1)^2)+(diff(B3,a2)^2)*Q(2,2)^2+(diff(B3,a3)^2)*Q(3,3)^2+(diff(B3,b1)^2)*Q(4,4)^2+(diff(B3,b2)^2)*Q(5,5)^2)+(diff(B3,b3)^2)*Q(6,6)^2;

sig_a1 = double(subs(sig_a1, [a1 a2 b1 b2], [a_1 a_2 b_1 b_2]));
sig_a2 = double(subs(sig_a2, [a1 a2 b1 b2], [a_1 a_2 b_1 b_2]));
sig_a3 = double(subs(sig_a3, [a1 a2 a3 b1 b2 b3], [a_1 a_2 a_3 b_1 b_2 b_3]));
sig_b1 = double(subs(sig_b1, [a1 a2 b1 b2], [a_1 a_2 b_1 b_2]));
sig_b2 = double(subs(sig_b2, [a1 a2 b1 b2], [a_1 a_2 b_1 b_2]));
sig_b3 = double(subs(sig_b3, [a1 a2 a3 b1 b2 b3], [a_1 a_2 a_3 b_1 b_2 b_3]));


fprintf('10167BW_(r,c)->(x,y)\n');
fprintf('n: %d\n', n);
fprintf('u: %d\n', u);
fprintf('df: %d\n', n-u);
disp('觀測值矩陣:');
disp(W2);
disp('改正數:');
disp(v);
disp('最或是值:');
disp(W2+v);
disp('單位權中誤差:');
disp(sigma);
disp('未知數:');
disp(x);

%輸出a1~b3中誤差
fprintf('後驗中誤差');
fprintf('\n');
fprintf('a1中誤差:%.4f',sig_a1);
fprintf('\n');
fprintf('a2中誤差:%.4f',sig_a2);
fprintf('\n');
fprintf('a3中誤差:%.4f',sig_a3);
fprintf('\n');
fprintf('b1中誤差:%.4f',sig_b1);
fprintf('\n');
fprintf('b2中誤差:%.4f',sig_b2);
fprintf('\n');
fprintf('b3中誤差:%.4f',sig_b3);

