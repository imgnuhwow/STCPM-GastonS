% ==============================================================================
% Mo hinh quy hoach rang buoc (MiniZinc) tim vet TUYEN TINH
% Bo tham so: Bo 2 - Lop moi n8 = 138 + Top #1 R_e = R_w
% Trang thai: 5 hang x 64 cot = 320 bit
% Tham so   : R_e = R_w = (0, 43, 44, 26, 33)
%             R_theta   = (11, 1, 38, 9, 24, 46, 48, 54)
% Ghi chu   : Bang LAT cua S-box chi (5 bit) duoc noi vao cuoi file nay.
% ==============================================================================
include "globals.mzn";
include "chuffed.mzn";

int :nr;              % So vong can danh gia (mac dinh nr = 3)
int :wordsize = 64;   % Do dai moi hang (64 bit)
int :bit = 320;       % Tong kich thuoc trang thai (5 x 64 = 320 bit)
int :R = nr - 1;      % Chi so vong chay tu 0 den R

% Khai bao cac mang trang thai trung gian qua tung tang
array [0..R,0..4, 0..wordsize-1] of var 0..1: statestart; % Truoc tang S-box chi
array [0..R,0..4, 0..wordsize-1] of var 0..1: state_east; % Sau tang dich rho_east
array [0..R,0..4, 0..wordsize-1] of var 0..1: state_F;    % Thanh phan F_j trong STCPM
array [0..R,0..2, 0..wordsize-1] of var 0..1: state_E;    % E0 (=P), E1 (=Q), Eall (=E)
array [0..R,0..4, 0..wordsize-1] of var 0..1: state_Aj;   % Du phong truoc rho_west
array [0..R,0..4, 0..wordsize-1] of var 0..1: stateend;   % Sau tang S-box chi

% Mang trong so cua tung S-box (da nhan 100 de dung so nguyen)
array [0..64*(R+1)-1] of var {0,100,200,241,300,400}: prb;
var int: obj;                 % Ham muc tieu: tong trong so (x100)
constraint obj <= 32000;
constraint obj >= 1;          % Loai bo vet tam thuong toan 0
constraint obj = sum(prb);
array [0..R,0..63] of var bool: sboxes; % Danh dau S-box tich cuc o moi vong

% ------------------------------------------------------------------------------
% 1. Tang phi tuyen chi: 64 S-box 5 bit song song (rang buoc bang LAT)
% ------------------------------------------------------------------------------
constraint forall (r in 0..R, i in 0..wordsize-1) (
    table([statestart[r,0,i], statestart[r,1,i], statestart[r,2,i], statestart[r,3,i], statestart[r,4,i],
           stateend[r,0,i],   stateend[r,1,i],   stateend[r,2,i],   stateend[r,3,i],   stateend[r,4,i],
           prb[64*(r)+i]], DDT));

% ------------------------------------------------------------------------------
% 2. Tang dich vong rho_east voi R_e = (0, 43, 44, 26, 33)
% ------------------------------------------------------------------------------
constraint forall (r in 0..R-1) (
let {
    array [0..wordsize-1] of var 0..1:tmp=array1d(0..wordsize-1,[stateend[r,0,j] | j in 0..wordsize-1]),
    array [0..wordsize-1] of var 0..1:tmpb=array1d(0..wordsize-1,[state_east[r,0,j] | j in 0..wordsize-1])
}
in Xor2(tmp,tmpb)
);

constraint forall (r in 0..R-1) (
let {
    array [0..wordsize-1] of var 0..1:tmp=RRot(array1d(0..wordsize-1,[stateend[r,1,j] | j in 0..wordsize-1]),43),
    array [0..wordsize-1] of var 0..1:tmpb=array1d(0..wordsize-1,[state_east[r,1,j] | j in 0..wordsize-1])
}
in Xor2(tmp,tmpb)
);

constraint forall (r in 0..R-1) (
let {
    array [0..wordsize-1] of var 0..1:tmp=RRot(array1d(0..wordsize-1,[stateend[r,2,j] | j in 0..wordsize-1]),44),
    array [0..wordsize-1] of var 0..1:tmpb=array1d(0..wordsize-1,[state_east[r,2,j] | j in 0..wordsize-1])
}
in Xor2(tmp,tmpb)
);

constraint forall (r in 0..R-1) (
let {
    array [0..wordsize-1] of var 0..1:tmp=RRot(array1d(0..wordsize-1,[stateend[r,3,j] | j in 0..wordsize-1]),26),
    array [0..wordsize-1] of var 0..1:tmpb=array1d(0..wordsize-1,[state_east[r,3,j] | j in 0..wordsize-1])
}
in Xor2(tmp,tmpb)
);

constraint forall (r in 0..R-1) (
let {
    array [0..wordsize-1] of var 0..1:tmp=RRot(array1d(0..wordsize-1,[stateend[r,4,j] | j in 0..wordsize-1]),33),
    array [0..wordsize-1] of var 0..1:tmpb=array1d(0..wordsize-1,[state_east[r,4,j] | j in 0..wordsize-1])
}
in Xor2(tmp,tmpb)
);

% ------------------------------------------------------------------------------
% 3. Tang tron STCPM theta: tinh chan le cot thu nhat P (E0) va thu hai Q (E1)
% ------------------------------------------------------------------------------
% E0 = P = A0 + A1 + A2 + A3 + A4
constraint forall (r in 0..R-1) (
let {
    array [0..wordsize-1] of var 0..1:tmp=array1d(0..wordsize-1,[state_east[r,0,j] | j in 0..wordsize-1]),
    array [0..wordsize-1] of var 0..1:tmpb=array1d(0..wordsize-1,[state_east[r,1,j] | j in 0..wordsize-1]),
    array [0..wordsize-1] of var 0..1:tmpc=array1d(0..wordsize-1,[state_east[r,2,j] | j in 0..wordsize-1]),
    array [0..wordsize-1] of var 0..1:tmpd=array1d(0..wordsize-1,[state_east[r,3,j] | j in 0..wordsize-1]),
    array [0..wordsize-1] of var 0..1:tmpe=array1d(0..wordsize-1,[state_east[r,4,j] | j in 0..wordsize-1]),
    array [0..wordsize-1] of var 0..1:tmpf=array1d(0..wordsize-1,[state_E[r,0,j] | j in 0..wordsize-1])
}
in Xor6(tmp,tmpb,tmpc,tmpd,tmpe,tmpf)
);

% E1 = Q = sum(Rot(Aj, t_j)) voi (t_0..t_4) = (9, 24, 46, 48, 54)
constraint forall (r in 0..R-1) (
let {
    array [0..wordsize-1] of var 0..1:tmp=RRot(array1d(0..wordsize-1,[state_east[r,0,j] | j in 0..wordsize-1]),9),
    array [0..wordsize-1] of var 0..1:tmpb=RRot(array1d(0..wordsize-1,[state_east[r,1,j] | j in 0..wordsize-1]),24),
    array [0..wordsize-1] of var 0..1:tmpc=RRot(array1d(0..wordsize-1,[state_east[r,2,j] | j in 0..wordsize-1]),46),
    array [0..wordsize-1] of var 0..1:tmpd=RRot(array1d(0..wordsize-1,[state_east[r,3,j] | j in 0..wordsize-1]),48),
    array [0..wordsize-1] of var 0..1:tmpe=RRot(array1d(0..wordsize-1,[state_east[r,4,j] | j in 0..wordsize-1]),54),
    array [0..wordsize-1] of var 0..1:tmpf=array1d(0..wordsize-1,[state_E[r,1,j] | j in 0..wordsize-1])
}
in Xor6(tmp,tmpb,tmpc,tmpd,tmpe,tmpf)
);

% Eall = E = P + Rot(P, r) voi r = 1
constraint forall (r in 0..R-1) (
let {
    array [0..wordsize-1] of var 0..1:tmp=array1d(0..wordsize-1,[state_E[r,0,j] | j in 0..wordsize-1]),
    array [0..wordsize-1] of var 0..1:tmpb=RRot(array1d(0..wordsize-1,[state_E[r,0,j] | j in 0..wordsize-1]),1),
    array [0..wordsize-1] of var 0..1:tmpc=array1d(0..wordsize-1,[state_E[r,2,j] | j in 0..wordsize-1]),
}
in Xor3(tmp,tmpb,tmpc)
);

% F_j = Rot(Q, t_j) + Rot(Q, (t_j + s) mod 64) voi s = 38
% F0 (t_0 = 9, (t_0 + 38) mod 64 = 47)
constraint forall (r in 0..R-1) (
let {
    array [0..wordsize-1] of var 0..1:tmp=RRot(array1d(0..wordsize-1,[state_E[r,1,j] | j in 0..wordsize-1]),9),
    array [0..wordsize-1] of var 0..1:tmpb=RRot(array1d(0..wordsize-1,[state_E[r,1,j] | j in 0..wordsize-1]),47),
    array [0..wordsize-1] of var 0..1:tmpc=array1d(0..wordsize-1,[state_F[r,0,j] | j in 0..wordsize-1]),
}
in Xor3(tmp,tmpb,tmpc)
);

% F1 (t_1 = 24, (t_1 + 38) mod 64 = 62)
constraint forall (r in 0..R-1) (
let {
    array [0..wordsize-1] of var 0..1:tmp=RRot(array1d(0..wordsize-1,[state_E[r,1,j] | j in 0..wordsize-1]),24),
    array [0..wordsize-1] of var 0..1:tmpb=RRot(array1d(0..wordsize-1,[state_E[r,1,j] | j in 0..wordsize-1]),62),
    array [0..wordsize-1] of var 0..1:tmpc=array1d(0..wordsize-1,[state_F[r,1,j] | j in 0..wordsize-1]),
}
in Xor3(tmp,tmpb,tmpc)
);

% F2 (t_2 = 46, (t_2 + 38) mod 64 = 20)
constraint forall (r in 0..R-1) (
let {
    array [0..wordsize-1] of var 0..1:tmp=RRot(array1d(0..wordsize-1,[state_E[r,1,j] | j in 0..wordsize-1]),46),
    array [0..wordsize-1] of var 0..1:tmpb=RRot(array1d(0..wordsize-1,[state_E[r,1,j] | j in 0..wordsize-1]),20),
    array [0..wordsize-1] of var 0..1:tmpc=array1d(0..wordsize-1,[state_F[r,2,j] | j in 0..wordsize-1]),
}
in Xor3(tmp,tmpb,tmpc)
);

% F3 (t_3 = 48, (t_3 + 38) mod 64 = 22)
constraint forall (r in 0..R-1) (
let {
    array [0..wordsize-1] of var 0..1:tmp=RRot(array1d(0..wordsize-1,[state_E[r,1,j] | j in 0..wordsize-1]),48),
    array [0..wordsize-1] of var 0..1:tmpb=RRot(array1d(0..wordsize-1,[state_E[r,1,j] | j in 0..wordsize-1]),22),
    array [0..wordsize-1] of var 0..1:tmpc=array1d(0..wordsize-1,[state_F[r,3,j] | j in 0..wordsize-1]),
}
in Xor3(tmp,tmpb,tmpc)
);

% F4 (t_4 = 54, (t_4 + 38) mod 64 = 28)
constraint forall (r in 0..R-1) (
let {
    array [0..wordsize-1] of var 0..1:tmp=RRot(array1d(0..wordsize-1,[state_E[r,1,j] | j in 0..wordsize-1]),54),
    array [0..wordsize-1] of var 0..1:tmpb=RRot(array1d(0..wordsize-1,[state_E[r,1,j] | j in 0..wordsize-1]),28),
    array [0..wordsize-1] of var 0..1:tmpc=array1d(0..wordsize-1,[state_F[r,4,j] | j in 0..wordsize-1]),
}
in Xor3(tmp,tmpb,tmpc)
);

% ------------------------------------------------------------------------------
% 4. Cap nhat cac hang A_j (u = 11) ket hop tang dich rho_west -> vong r+1
% ------------------------------------------------------------------------------
% Hang 0 ((64 - 0) mod 64 = 0)
constraint forall (r in 0..R-1) (
let {
    array [0..wordsize-1] of var 0..1:tmp=array1d(0..wordsize-1,[state_east[r,0,j] | j in 0..wordsize-1]),
    array [0..wordsize-1] of var 0..1:tmpb=RRot(array1d(0..wordsize-1,[state_E[r,2,j] | j in 0..wordsize-1]),11),
    array [0..wordsize-1] of var 0..1:tmpc=RRot(array1d(0..wordsize-1,[state_F[r,0,j] | j in 0..wordsize-1]),11),
    array [0..wordsize-1] of var 0..1:tmpd=array1d(0..wordsize-1,[statestart[r+1,0,j] | j in 0..wordsize-1])
}
in Xor4(tmp,tmpb,tmpc,tmpd)
);

% Hang 1 ((64 - 43) mod 64 = 21)
constraint forall (r in 0..R-1) (
let {
    array [0..wordsize-1] of var 0..1:tmp=array1d(0..wordsize-1,[state_east[r,1,j] | j in 0..wordsize-1]),
    array [0..wordsize-1] of var 0..1:tmpb=RRot(array1d(0..wordsize-1,[state_E[r,2,j] | j in 0..wordsize-1]),11),
    array [0..wordsize-1] of var 0..1:tmpc=RRot(array1d(0..wordsize-1,[state_F[r,1,j] | j in 0..wordsize-1]),11),
    array [0..wordsize-1] of var 0..1:tmpd=RRot(array1d(0..wordsize-1,[statestart[r+1,1,j] | j in 0..wordsize-1]),21)
}
in Xor4(tmp,tmpb,tmpc,tmpd)
);

% Hang 2 ((64 - 44) mod 64 = 20)
constraint forall (r in 0..R-1) (
let {
    array [0..wordsize-1] of var 0..1:tmp=array1d(0..wordsize-1,[state_east[r,2,j] | j in 0..wordsize-1]),
    array [0..wordsize-1] of var 0..1:tmpb=RRot(array1d(0..wordsize-1,[state_E[r,2,j] | j in 0..wordsize-1]),11),
    array [0..wordsize-1] of var 0..1:tmpc=RRot(array1d(0..wordsize-1,[state_F[r,2,j] | j in 0..wordsize-1]),11),
    array [0..wordsize-1] of var 0..1:tmpd=RRot(array1d(0..wordsize-1,[statestart[r+1,2,j] | j in 0..wordsize-1]),20)
}
in Xor4(tmp,tmpb,tmpc,tmpd)
);

% Hang 3 ((64 - 26) mod 64 = 38)
constraint forall (r in 0..R-1) (
let {
    array [0..wordsize-1] of var 0..1:tmp=array1d(0..wordsize-1,[state_east[r,3,j] | j in 0..wordsize-1]),
    array [0..wordsize-1] of var 0..1:tmpb=RRot(array1d(0..wordsize-1,[state_E[r,2,j] | j in 0..wordsize-1]),11),
    array [0..wordsize-1] of var 0..1:tmpc=RRot(array1d(0..wordsize-1,[state_F[r,3,j] | j in 0..wordsize-1]),11),
    array [0..wordsize-1] of var 0..1:tmpd=RRot(array1d(0..wordsize-1,[statestart[r+1,3,j] | j in 0..wordsize-1]),38)
}
in Xor4(tmp,tmpb,tmpc,tmpd)
);

% Hang 4 ((64 - 33) mod 64 = 31)
constraint forall (r in 0..R-1) (
let {
    array [0..wordsize-1] of var 0..1:tmp=array1d(0..wordsize-1,[state_east[r,4,j] | j in 0..wordsize-1]),
    array [0..wordsize-1] of var 0..1:tmpb=RRot(array1d(0..wordsize-1,[state_E[r,2,j] | j in 0..wordsize-1]),11),
    array [0..wordsize-1] of var 0..1:tmpc=RRot(array1d(0..wordsize-1,[state_F[r,4,j] | j in 0..wordsize-1]),11),
    array [0..wordsize-1] of var 0..1:tmpd=RRot(array1d(0..wordsize-1,[statestart[r+1,4,j] | j in 0..wordsize-1]),31)
}
in Xor4(tmp,tmpb,tmpc,tmpd)
);

% ------------------------------------------------------------------------------
% 5. Chien luoc tim kiem (uu tien S-box tich cuc it nhat truoc)
% ------------------------------------------------------------------------------
ann: search_ann;
search_ann = seq_search([
    int_search(row(sboxes,0), random_order, indomain_min, complete),
    int_search(row(sboxes,1), random_order, indomain_min, complete),
    int_search(array1d(prb), occurrence, indomain_min, complete)]);

constraint forall(k in 0..R, j in 0..63) (sboxes[k,j] = checkActive([statestart[k,i,j] | i in 0..4]));

solve :: restart_constant(10000)
:: search_ann minimize obj;

% ------------------------------------------------------------------------------
% 6. Cac ham va vi tu ho tro (dich vong, XOR nhieu mang, kiem tra S-box tich cuc)
% ------------------------------------------------------------------------------
function array[0..wordsize-1] of var 0..1: RRot(array[0..(wordsize-1)] of var 0..1: X, int: val)=
array1d(0..wordsize-1, [X[(wordsize+j-val) mod wordsize] | j in 0..wordsize-1]);

predicate Xor4(
  array[0..wordsize-1] of var 0..1: a,
  array[0..wordsize-1] of var 0..1: b,
  array[0..wordsize-1] of var 0..1: c,
  array[0..wordsize-1] of var 0..1: d)=
    forall(i in 0..wordsize-1)(a[i]+b[i]+c[i]+d[i] in {0,2,4});

predicate Xor3(
  array[0..wordsize-1] of var 0..1: a,
  array[0..wordsize-1] of var 0..1: b,
  array[0..wordsize-1] of var 0..1: c)=
    forall(i in 0..wordsize-1)(a[i]+b[i]+c[i] in {0,2});

predicate Xor2(
  array[0..wordsize-1] of var 0..1: a,
  array[0..wordsize-1] of var 0..1: b,)=
    forall(i in 0..wordsize-1)(a[i]+b[i] in {0,2});

predicate Xor5(
  array[0..wordsize-1] of var 0..1: a,
  array[0..wordsize-1] of var 0..1: b,
  array[0..wordsize-1] of var 0..1: c,
  array[0..wordsize-1] of var 0..1: d,
  array[0..wordsize-1] of var 0..1: e)=
    forall(i in 0..wordsize-1)(a[i]+b[i]+c[i]+d[i]+e[i] in {0,2,4});

predicate Xor6(
  array[0..wordsize-1] of var 0..1: a,
  array[0..wordsize-1] of var 0..1: b,
  array[0..wordsize-1] of var 0..1: c,
  array[0..wordsize-1] of var 0..1: d,
  array[0..wordsize-1] of var 0..1: e,
  array[0..wordsize-1] of var 0..1: f)=
    forall(i in 0..wordsize-1)(a[i]+b[i]+c[i]+d[i]+e[i]+f[i] in {0,2,4,6});

predicate checkActive(array[int] of var 0..1: a) =
    let { int: len = length(a) }
    in sum(i in 1..len) (a[i]) > 0;

% Dem so S-box tich cuc moi vong de in ket qua
array[0..R] of var int: Sboxes;
constraint forall (k in 0..R)(
  Sboxes[k] = sum(j in 0..63)(bool2int(checkActive([statestart[k,i,j] | i in 0..4])))
);

% Dinh dang xuat ket qua bang tieng Viet khong dau
output [
    if i==0 then "\n Vong " ++ show(r) ++ "\n Truoc S-box (chi) :\n" else "" endif
    ++ if i<5 then show([statestart[r,i,j] | j in 0..wordsize-1]) ++ " \n" else "" endif ++
    if i==4 then " Sau S-box (chi) :\n" else "" endif
    ++ if i>=4 then show([stateend[r,i-4,j] | j in 0..wordsize-1]) ++ " \n" else "" endif | r in 0..R, i in 0..8]
    ++ ["So S-box tich cuc moi vong: " ++ show([Sboxes[i] | i in 0..R]) ++ " | Tong trong so (x100): " ++ show(obj) ++ "\n"]
    ++ ["Trong so 64 S-box vong " ++ show(k) ++ ": " ++ show([prb[i] | i in 64*k..64*(k+1)-1]) ++ " | Tong vong: " ++ show(sum([prb[i] | i in 64*k..64*(k+1)-1])) ++ "\n" | k in 0..R];

array [1..377, 1..11] of int : DDT = array2d(1..377,1..11,[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 200, 0, 0, 0, 0, 1, 0, 1, 0, 0, 1, 200, 0, 0, 0, 0, 1, 1, 0, 0, 0, 1, 200, 0, 0, 0, 0, 1, 1, 1, 0, 0, 1, 200, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 200, 0, 0, 0, 1, 0, 0, 0, 0, 1, 1, 200, 0, 0, 0, 1, 0, 1, 0, 0, 1, 0, 200, 0, 0, 0, 1, 0, 1, 0, 0, 1, 1, 200, 0, 0, 0, 1, 1, 0, 0, 0, 1, 0, 200, 0, 0, 0, 1, 1, 0, 1, 0, 1, 1, 200, 0, 0, 0, 1, 1, 1, 0, 0, 1, 0, 200, 0, 0, 0, 1, 1, 1, 1, 0, 1, 1, 200, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 200, 0, 0, 1, 0, 0, 0, 0, 1, 0, 1, 200, 0, 0, 1, 0, 0, 0, 0, 1, 1, 0, 200, 0, 0, 1, 0, 0, 0, 0, 1, 1, 1, 200, 0, 0, 1, 0, 1, 0, 0, 1, 0, 0, 300, 0, 0, 1, 0, 1, 0, 0, 1, 0, 1, 300, 0, 0, 1, 0, 1, 0, 0, 1, 1, 0, 300, 0, 0, 1, 0, 1, 0, 0, 1, 1, 1, 300, 0, 0, 1, 0, 1, 0, 1, 1, 0, 0, 300, 0, 0, 1, 0, 1, 0, 1, 1, 0, 1, 300, 0, 0, 1, 0, 1, 0, 1, 1, 1, 0, 300, 0, 0, 1, 0, 1, 0, 1, 1, 1, 1, 300, 0, 0, 1, 0, 1, 1, 0, 1, 0, 0, 300, 0, 0, 1, 0, 1, 1, 0, 1, 0, 1, 300, 0, 0, 1, 0, 1, 1, 0, 1, 1, 0, 300, 0, 0, 1, 0, 1, 1, 0, 1, 1, 1, 300, 0, 0, 1, 0, 1, 1, 1, 1, 0, 0, 300, 0, 0, 1, 0, 1, 1, 1, 1, 0, 1, 300, 0, 0, 1, 0, 1, 1, 1, 1, 1, 0, 300, 0, 0, 1, 0, 1, 1, 1, 1, 1, 1, 300, 0, 0, 1, 1, 0, 0, 0, 1, 0, 0, 200, 0, 0, 1, 1, 0, 0, 0, 1, 0, 1, 200, 0, 0, 1, 1, 0, 1, 0, 1, 1, 0, 200, 0, 0, 1, 1, 0, 1, 0, 1, 1, 1, 200, 0, 0, 1, 1, 1, 0, 0, 1, 0, 0, 300, 0, 0, 1, 1, 1, 0, 0, 1, 0, 1, 300, 0, 0, 1, 1, 1, 0, 0, 1, 1, 0, 300, 0, 0, 1, 1, 1, 0, 0, 1, 1, 1, 300, 0, 0, 1, 1, 1, 0, 1, 1, 0, 0, 300, 0, 0, 1, 1, 1, 0, 1, 1, 0, 1, 300, 0, 0, 1, 1, 1, 0, 1, 1, 1, 0, 300, 0, 0, 1, 1, 1, 0, 1, 1, 1, 1, 300, 0, 0, 1, 1, 1, 1, 0, 1, 0, 0, 300, 0, 0, 1, 1, 1, 1, 0, 1, 0, 1, 300, 0, 0, 1, 1, 1, 1, 0, 1, 1, 0, 300, 0, 0, 1, 1, 1, 1, 0, 1, 1, 1, 300, 0, 0, 1, 1, 1, 1, 1, 1, 0, 0, 300, 0, 0, 1, 1, 1, 1, 1, 1, 0, 1, 300, 0, 0, 1, 1, 1, 1, 1, 1, 1, 0, 300, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 300, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 200, 0, 1, 0, 0, 0, 0, 1, 0, 1, 0, 200, 0, 1, 0, 0, 0, 0, 1, 1, 0, 0, 200, 0, 1, 0, 0, 0, 0, 1, 1, 1, 0, 200, 0, 1, 0, 0, 1, 0, 0, 0, 0, 1, 300, 0, 1, 0, 0, 1, 0, 0, 0, 1, 1, 300, 0, 1, 0, 0, 1, 0, 0, 1, 0, 1, 300, 0, 1, 0, 0, 1, 0, 0, 1, 1, 1, 300, 0, 1, 0, 0, 1, 0, 1, 0, 0, 1, 300, 0, 1, 0, 0, 1, 0, 1, 0, 1, 1, 300, 0, 1, 0, 0, 1, 0, 1, 1, 0, 1, 300, 0, 1, 0, 0, 1, 0, 1, 1, 1, 1, 300, 0, 1, 0, 0, 1, 1, 0, 0, 0, 1, 300, 0, 1, 0, 0, 1, 1, 0, 0, 1, 1, 300, 0, 1, 0, 0, 1, 1, 0, 1, 0, 1, 300, 0, 1, 0, 0, 1, 1, 0, 1, 1, 1, 300, 0, 1, 0, 0, 1, 1, 1, 0, 0, 1, 300, 0, 1, 0, 0, 1, 1, 1, 0, 1, 1, 300, 0, 1, 0, 0, 1, 1, 1, 1, 0, 1, 300, 0, 1, 0, 0, 1, 1, 1, 1, 1, 1, 300, 0, 1, 0, 1, 0, 0, 1, 0, 0, 0, 300, 0, 1, 0, 1, 0, 0, 1, 0, 0, 1, 300, 0, 1, 0, 1, 0, 0, 1, 0, 1, 0, 300, 0, 1, 0, 1, 0, 0, 1, 0, 1, 1, 300, 0, 1, 0, 1, 0, 0, 1, 1, 0, 0, 300, 0, 1, 0, 1, 0, 0, 1, 1, 0, 1, 300, 0, 1, 0, 1, 0, 0, 1, 1, 1, 0, 300, 0, 1, 0, 1, 0, 0, 1, 1, 1, 1, 300, 0, 1, 0, 1, 0, 1, 1, 0, 0, 0, 300, 0, 1, 0, 1, 0, 1, 1, 0, 0, 1, 300, 0, 1, 0, 1, 0, 1, 1, 0, 1, 0, 300, 0, 1, 0, 1, 0, 1, 1, 0, 1, 1, 300, 0, 1, 0, 1, 0, 1, 1, 1, 0, 0, 300, 0, 1, 0, 1, 0, 1, 1, 1, 0, 1, 300, 0, 1, 0, 1, 0, 1, 1, 1, 1, 0, 300, 0, 1, 0, 1, 0, 1, 1, 1, 1, 1, 300, 0, 1, 0, 1, 1, 0, 0, 0, 0, 1, 300, 0, 1, 0, 1, 1, 0, 0, 0, 1, 1, 300, 0, 1, 0, 1, 1, 0, 0, 1, 0, 1, 300, 0, 1, 0, 1, 1, 0, 0, 1, 1, 1, 300, 0, 1, 0, 1, 1, 0, 1, 0, 0, 0, 300, 0, 1, 0, 1, 1, 0, 1, 0, 1, 0, 300, 0, 1, 0, 1, 1, 0, 1, 1, 0, 0, 300, 0, 1, 0, 1, 1, 0, 1, 1, 1, 0, 300, 0, 1, 0, 1, 1, 1, 0, 0, 0, 1, 300, 0, 1, 0, 1, 1, 1, 0, 0, 1, 1, 300, 0, 1, 0, 1, 1, 1, 0, 1, 0, 1, 300, 0, 1, 0, 1, 1, 1, 0, 1, 1, 1, 300, 0, 1, 0, 1, 1, 1, 1, 0, 0, 0, 300, 0, 1, 0, 1, 1, 1, 1, 0, 1, 0, 300, 0, 1, 0, 1, 1, 1, 1, 1, 0, 0, 300, 0, 1, 0, 1, 1, 1, 1, 1, 1, 0, 300, 0, 1, 1, 0, 0, 0, 1, 0, 0, 0, 200, 0, 1, 1, 0, 0, 0, 1, 0, 1, 0, 200, 0, 1, 1, 0, 0, 0, 1, 1, 0, 1, 200, 0, 1, 1, 0, 0, 0, 1, 1, 1, 1, 200, 0, 1, 1, 0, 1, 0, 0, 0, 0, 1, 300, 0, 1, 1, 0, 1, 0, 0, 0, 1, 1, 300, 0, 1, 1, 0, 1, 0, 0, 1, 0, 0, 300, 0, 1, 1, 0, 1, 0, 0, 1, 1, 0, 300, 0, 1, 1, 0, 1, 0, 1, 0, 0, 1, 300, 0, 1, 1, 0, 1, 0, 1, 0, 1, 1, 300, 0, 1, 1, 0, 1, 0, 1, 1, 0, 0, 300, 0, 1, 1, 0, 1, 0, 1, 1, 1, 0, 300, 0, 1, 1, 0, 1, 1, 0, 0, 0, 1, 300, 0, 1, 1, 0, 1, 1, 0, 0, 1, 1, 300, 0, 1, 1, 0, 1, 1, 0, 1, 0, 0, 300, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 300, 0, 1, 1, 0, 1, 1, 1, 0, 0, 1, 300, 0, 1, 1, 0, 1, 1, 1, 0, 1, 1, 300, 0, 1, 1, 0, 1, 1, 1, 1, 0, 0, 300, 0, 1, 1, 0, 1, 1, 1, 1, 1, 0, 300, 0, 1, 1, 1, 0, 0, 1, 0, 0, 0, 300, 0, 1, 1, 1, 0, 0, 1, 0, 0, 1, 300, 0, 1, 1, 1, 0, 0, 1, 0, 1, 0, 300, 0, 1, 1, 1, 0, 0, 1, 0, 1, 1, 300, 0, 1, 1, 1, 0, 0, 1, 1, 0, 0, 300, 0, 1, 1, 1, 0, 0, 1, 1, 0, 1, 300, 0, 1, 1, 1, 0, 0, 1, 1, 1, 0, 300, 0, 1, 1, 1, 0, 0, 1, 1, 1, 1, 300, 0, 1, 1, 1, 0, 1, 1, 0, 0, 0, 300, 0, 1, 1, 1, 0, 1, 1, 0, 0, 1, 300, 0, 1, 1, 1, 0, 1, 1, 0, 1, 0, 300, 0, 1, 1, 1, 0, 1, 1, 0, 1, 1, 300, 0, 1, 1, 1, 0, 1, 1, 1, 0, 0, 300, 0, 1, 1, 1, 0, 1, 1, 1, 0, 1, 300, 0, 1, 1, 1, 0, 1, 1, 1, 1, 0, 300, 0, 1, 1, 1, 0, 1, 1, 1, 1, 1, 300, 0, 1, 1, 1, 1, 0, 0, 0, 0, 1, 300, 0, 1, 1, 1, 1, 0, 0, 0, 1, 1, 300, 0, 1, 1, 1, 1, 0, 0, 1, 0, 0, 300, 0, 1, 1, 1, 1, 0, 0, 1, 1, 0, 300, 0, 1, 1, 1, 1, 0, 1, 0, 0, 0, 300, 0, 1, 1, 1, 1, 0, 1, 0, 1, 0, 300, 0, 1, 1, 1, 1, 0, 1, 1, 0, 1, 300, 0, 1, 1, 1, 1, 0, 1, 1, 1, 1, 300, 0, 1, 1, 1, 1, 1, 0, 0, 0, 1, 300, 0, 1, 1, 1, 1, 1, 0, 0, 1, 1, 300, 0, 1, 1, 1, 1, 1, 0, 1, 0, 0, 300, 0, 1, 1, 1, 1, 1, 0, 1, 1, 0, 300, 0, 1, 1, 1, 1, 1, 1, 0, 0, 0, 300, 0, 1, 1, 1, 1, 1, 1, 0, 1, 0, 300, 0, 1, 1, 1, 1, 1, 1, 1, 0, 1, 300, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 300, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 200, 1, 0, 0, 0, 0, 1, 0, 1, 0, 0, 200, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 200, 1, 0, 0, 0, 0, 1, 1, 1, 0, 0, 200, 1, 0, 0, 0, 1, 0, 0, 0, 0, 1, 200, 1, 0, 0, 0, 1, 0, 1, 0, 0, 1, 200, 1, 0, 0, 0, 1, 1, 0, 1, 0, 1, 200, 1, 0, 0, 0, 1, 1, 1, 1, 0, 1, 200, 1, 0, 0, 1, 0, 0, 0, 0, 1, 0, 300, 1, 0, 0, 1, 0, 0, 0, 0, 1, 1, 300, 1, 0, 0, 1, 0, 0, 0, 1, 1, 0, 300, 1, 0, 0, 1, 0, 0, 0, 1, 1, 1, 300, 1, 0, 0, 1, 0, 0, 1, 0, 1, 0, 300, 1, 0, 0, 1, 0, 0, 1, 0, 1, 1, 300, 1, 0, 0, 1, 0, 0, 1, 1, 1, 0, 300, 1, 0, 0, 1, 0, 0, 1, 1, 1, 1, 300, 1, 0, 0, 1, 0, 1, 0, 0, 1, 0, 300, 1, 0, 0, 1, 0, 1, 0, 0, 1, 1, 300, 1, 0, 0, 1, 0, 1, 0, 1, 1, 0, 300, 1, 0, 0, 1, 0, 1, 0, 1, 1, 1, 300, 1, 0, 0, 1, 0, 1, 1, 0, 1, 0, 300, 1, 0, 0, 1, 0, 1, 1, 0, 1, 1, 300, 1, 0, 0, 1, 0, 1, 1, 1, 1, 0, 300, 1, 0, 0, 1, 0, 1, 1, 1, 1, 1, 300, 1, 0, 0, 1, 1, 0, 0, 0, 1, 0, 300, 1, 0, 0, 1, 1, 0, 0, 0, 1, 1, 300, 1, 0, 0, 1, 1, 0, 0, 1, 1, 0, 300, 1, 0, 0, 1, 1, 0, 0, 1, 1, 1, 300, 1, 0, 0, 1, 1, 0, 1, 0, 1, 0, 300, 1, 0, 0, 1, 1, 0, 1, 0, 1, 1, 300, 1, 0, 0, 1, 1, 0, 1, 1, 1, 0, 300, 1, 0, 0, 1, 1, 0, 1, 1, 1, 1, 300, 1, 0, 0, 1, 1, 1, 0, 0, 1, 0, 300, 1, 0, 0, 1, 1, 1, 0, 0, 1, 1, 300, 1, 0, 0, 1, 1, 1, 0, 1, 1, 0, 300, 1, 0, 0, 1, 1, 1, 0, 1, 1, 1, 300, 1, 0, 0, 1, 1, 1, 1, 0, 1, 0, 300, 1, 0, 0, 1, 1, 1, 1, 0, 1, 1, 300, 1, 0, 0, 1, 1, 1, 1, 1, 1, 0, 300, 1, 0, 0, 1, 1, 1, 1, 1, 1, 1, 300, 1, 0, 1, 0, 0, 1, 0, 0, 0, 0, 300, 1, 0, 1, 0, 0, 1, 0, 0, 0, 1, 300, 1, 0, 1, 0, 0, 1, 0, 0, 1, 0, 300, 1, 0, 1, 0, 0, 1, 0, 0, 1, 1, 300, 1, 0, 1, 0, 0, 1, 0, 1, 0, 0, 300, 1, 0, 1, 0, 0, 1, 0, 1, 0, 1, 300, 1, 0, 1, 0, 0, 1, 0, 1, 1, 0, 300, 1, 0, 1, 0, 0, 1, 0, 1, 1, 1, 300, 1, 0, 1, 0, 0, 1, 1, 0, 0, 0, 300, 1, 0, 1, 0, 0, 1, 1, 0, 0, 1, 300, 1, 0, 1, 0, 0, 1, 1, 0, 1, 0, 300, 1, 0, 1, 0, 0, 1, 1, 0, 1, 1, 300, 1, 0, 1, 0, 0, 1, 1, 1, 0, 0, 300, 1, 0, 1, 0, 0, 1, 1, 1, 0, 1, 300, 1, 0, 1, 0, 0, 1, 1, 1, 1, 0, 300, 1, 0, 1, 0, 0, 1, 1, 1, 1, 1, 300, 1, 0, 1, 0, 1, 0, 0, 1, 0, 0, 300, 1, 0, 1, 0, 1, 0, 0, 1, 0, 1, 300, 1, 0, 1, 0, 1, 0, 0, 1, 1, 0, 300, 1, 0, 1, 0, 1, 0, 0, 1, 1, 1, 300, 1, 0, 1, 0, 1, 0, 1, 1, 0, 0, 300, 1, 0, 1, 0, 1, 0, 1, 1, 0, 1, 300, 1, 0, 1, 0, 1, 0, 1, 1, 1, 0, 300, 1, 0, 1, 0, 1, 0, 1, 1, 1, 1, 300, 1, 0, 1, 0, 1, 1, 0, 0, 0, 0, 300, 1, 0, 1, 0, 1, 1, 0, 0, 0, 1, 300, 1, 0, 1, 0, 1, 1, 0, 0, 1, 0, 300, 1, 0, 1, 0, 1, 1, 0, 0, 1, 1, 300, 1, 0, 1, 0, 1, 1, 1, 0, 0, 0, 300, 1, 0, 1, 0, 1, 1, 1, 0, 0, 1, 300, 1, 0, 1, 0, 1, 1, 1, 0, 1, 0, 300, 1, 0, 1, 0, 1, 1, 1, 0, 1, 1, 300, 1, 0, 1, 1, 0, 0, 0, 0, 1, 0, 300, 1, 0, 1, 1, 0, 0, 0, 0, 1, 1, 300, 1, 0, 1, 1, 0, 0, 0, 1, 1, 0, 300, 1, 0, 1, 1, 0, 0, 0, 1, 1, 1, 300, 1, 0, 1, 1, 0, 0, 1, 0, 1, 0, 300, 1, 0, 1, 1, 0, 0, 1, 0, 1, 1, 300, 1, 0, 1, 1, 0, 0, 1, 1, 1, 0, 300, 1, 0, 1, 1, 0, 0, 1, 1, 1, 1, 300, 1, 0, 1, 1, 0, 1, 0, 0, 0, 0, 300, 1, 0, 1, 1, 0, 1, 0, 0, 0, 1, 300, 1, 0, 1, 1, 0, 1, 0, 1, 0, 0, 300, 1, 0, 1, 1, 0, 1, 0, 1, 0, 1, 300, 1, 0, 1, 1, 0, 1, 1, 0, 0, 0, 300, 1, 0, 1, 1, 0, 1, 1, 0, 0, 1, 300, 1, 0, 1, 1, 0, 1, 1, 1, 0, 0, 300, 1, 0, 1, 1, 0, 1, 1, 1, 0, 1, 300, 1, 0, 1, 1, 1, 0, 0, 0, 1, 0, 300, 1, 0, 1, 1, 1, 0, 0, 0, 1, 1, 300, 1, 0, 1, 1, 1, 0, 0, 1, 0, 0, 300, 1, 0, 1, 1, 1, 0, 0, 1, 0, 1, 300, 1, 0, 1, 1, 1, 0, 1, 0, 1, 0, 300, 1, 0, 1, 1, 1, 0, 1, 0, 1, 1, 300, 1, 0, 1, 1, 1, 0, 1, 1, 0, 0, 300, 1, 0, 1, 1, 1, 0, 1, 1, 0, 1, 300, 1, 0, 1, 1, 1, 1, 0, 0, 0, 0, 300, 1, 0, 1, 1, 1, 1, 0, 0, 0, 1, 300, 1, 0, 1, 1, 1, 1, 0, 1, 1, 0, 300, 1, 0, 1, 1, 1, 1, 0, 1, 1, 1, 300, 1, 0, 1, 1, 1, 1, 1, 0, 0, 0, 300, 1, 0, 1, 1, 1, 1, 1, 0, 0, 1, 300, 1, 0, 1, 1, 1, 1, 1, 1, 1, 0, 300, 1, 0, 1, 1, 1, 1, 1, 1, 1, 1, 300, 1, 1, 0, 0, 0, 1, 0, 0, 0, 0, 200, 1, 1, 0, 0, 0, 1, 0, 1, 0, 0, 200, 1, 1, 0, 0, 0, 1, 1, 0, 1, 0, 200, 1, 1, 0, 0, 0, 1, 1, 1, 1, 0, 200, 1, 1, 0, 0, 1, 0, 0, 0, 0, 1, 300, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 300, 1, 1, 0, 0, 1, 0, 0, 1, 0, 1, 300, 1, 1, 0, 0, 1, 0, 0, 1, 1, 1, 300, 1, 1, 0, 0, 1, 0, 1, 0, 0, 1, 300, 1, 1, 0, 0, 1, 0, 1, 0, 1, 1, 300, 1, 1, 0, 0, 1, 0, 1, 1, 0, 1, 300, 1, 1, 0, 0, 1, 0, 1, 1, 1, 1, 300, 1, 1, 0, 0, 1, 1, 0, 0, 0, 1, 300, 1, 1, 0, 0, 1, 1, 0, 0, 1, 1, 300, 1, 1, 0, 0, 1, 1, 0, 1, 0, 1, 300, 1, 1, 0, 0, 1, 1, 0, 1, 1, 1, 300, 1, 1, 0, 0, 1, 1, 1, 0, 0, 1, 300, 1, 1, 0, 0, 1, 1, 1, 0, 1, 1, 300, 1, 1, 0, 0, 1, 1, 1, 1, 0, 1, 300, 1, 1, 0, 0, 1, 1, 1, 1, 1, 1, 300, 1, 1, 0, 1, 0, 0, 0, 0, 1, 0, 300, 1, 1, 0, 1, 0, 0, 0, 0, 1, 1, 300, 1, 1, 0, 1, 0, 0, 0, 1, 1, 0, 300, 1, 1, 0, 1, 0, 0, 0, 1, 1, 1, 300, 1, 1, 0, 1, 0, 0, 1, 0, 0, 0, 300, 1, 1, 0, 1, 0, 0, 1, 0, 0, 1, 300, 1, 1, 0, 1, 0, 0, 1, 1, 0, 0, 300, 1, 1, 0, 1, 0, 0, 1, 1, 0, 1, 300, 1, 1, 0, 1, 0, 1, 0, 0, 1, 0, 300, 1, 1, 0, 1, 0, 1, 0, 0, 1, 1, 300, 1, 1, 0, 1, 0, 1, 0, 1, 1, 0, 300, 1, 1, 0, 1, 0, 1, 0, 1, 1, 1, 300, 1, 1, 0, 1, 0, 1, 1, 0, 0, 0, 300, 1, 1, 0, 1, 0, 1, 1, 0, 0, 1, 300, 1, 1, 0, 1, 0, 1, 1, 1, 0, 0, 300, 1, 1, 0, 1, 0, 1, 1, 1, 0, 1, 300, 1, 1, 0, 1, 1, 0, 0, 0, 0, 1, 300, 1, 1, 0, 1, 1, 0, 0, 0, 1, 0, 300, 1, 1, 0, 1, 1, 0, 0, 1, 0, 1, 300, 1, 1, 0, 1, 1, 0, 0, 1, 1, 0, 300, 1, 1, 0, 1, 1, 0, 1, 0, 0, 0, 300, 1, 1, 0, 1, 1, 0, 1, 0, 1, 1, 300, 1, 1, 0, 1, 1, 0, 1, 1, 0, 0, 300, 1, 1, 0, 1, 1, 0, 1, 1, 1, 1, 300, 1, 1, 0, 1, 1, 1, 0, 0, 0, 1, 300, 1, 1, 0, 1, 1, 1, 0, 0, 1, 0, 300, 1, 1, 0, 1, 1, 1, 0, 1, 0, 1, 300, 1, 1, 0, 1, 1, 1, 0, 1, 1, 0, 300, 1, 1, 0, 1, 1, 1, 1, 0, 0, 0, 300, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1, 300, 1, 1, 0, 1, 1, 1, 1, 1, 0, 0, 300, 1, 1, 0, 1, 1, 1, 1, 1, 1, 1, 300, 1, 1, 1, 0, 0, 1, 0, 0, 0, 0, 300, 1, 1, 1, 0, 0, 1, 0, 0, 0, 1, 300, 1, 1, 1, 0, 0, 1, 0, 0, 1, 0, 300, 1, 1, 1, 0, 0, 1, 0, 0, 1, 1, 300, 1, 1, 1, 0, 0, 1, 0, 1, 0, 0, 300, 1, 1, 1, 0, 0, 1, 0, 1, 0, 1, 300, 1, 1, 1, 0, 0, 1, 0, 1, 1, 0, 300, 1, 1, 1, 0, 0, 1, 0, 1, 1, 1, 300, 1, 1, 1, 0, 0, 1, 1, 0, 0, 0, 300, 1, 1, 1, 0, 0, 1, 1, 0, 0, 1, 300, 1, 1, 1, 0, 0, 1, 1, 0, 1, 0, 300, 1, 1, 1, 0, 0, 1, 1, 0, 1, 1, 300, 1, 1, 1, 0, 0, 1, 1, 1, 0, 0, 300, 1, 1, 1, 0, 0, 1, 1, 1, 0, 1, 300, 1, 1, 1, 0, 0, 1, 1, 1, 1, 0, 300, 1, 1, 1, 0, 0, 1, 1, 1, 1, 1, 300, 1, 1, 1, 0, 1, 0, 0, 0, 0, 1, 300, 1, 1, 1, 0, 1, 0, 0, 0, 1, 1, 300, 1, 1, 1, 0, 1, 0, 0, 1, 0, 0, 300, 1, 1, 1, 0, 1, 0, 0, 1, 1, 0, 300, 1, 1, 1, 0, 1, 0, 1, 0, 0, 1, 300, 1, 1, 1, 0, 1, 0, 1, 0, 1, 1, 300, 1, 1, 1, 0, 1, 0, 1, 1, 0, 0, 300, 1, 1, 1, 0, 1, 0, 1, 1, 1, 0, 300, 1, 1, 1, 0, 1, 1, 0, 0, 0, 0, 300, 1, 1, 1, 0, 1, 1, 0, 0, 1, 0, 300, 1, 1, 1, 0, 1, 1, 0, 1, 0, 1, 300, 1, 1, 1, 0, 1, 1, 0, 1, 1, 1, 300, 1, 1, 1, 0, 1, 1, 1, 0, 0, 0, 300, 1, 1, 1, 0, 1, 1, 1, 0, 1, 0, 300, 1, 1, 1, 0, 1, 1, 1, 1, 0, 1, 300, 1, 1, 1, 0, 1, 1, 1, 1, 1, 1, 300, 1, 1, 1, 1, 0, 0, 0, 0, 1, 0, 300, 1, 1, 1, 1, 0, 0, 0, 0, 1, 1, 300, 1, 1, 1, 1, 0, 0, 0, 1, 1, 0, 300, 1, 1, 1, 1, 0, 0, 0, 1, 1, 1, 300, 1, 1, 1, 1, 0, 0, 1, 0, 0, 0, 300, 1, 1, 1, 1, 0, 0, 1, 0, 0, 1, 300, 1, 1, 1, 1, 0, 0, 1, 1, 0, 0, 300, 1, 1, 1, 1, 0, 0, 1, 1, 0, 1, 300, 1, 1, 1, 1, 0, 1, 0, 0, 0, 0, 300, 1, 1, 1, 1, 0, 1, 0, 0, 0, 1, 300, 1, 1, 1, 1, 0, 1, 0, 1, 0, 0, 300, 1, 1, 1, 1, 0, 1, 0, 1, 0, 1, 300, 1, 1, 1, 1, 0, 1, 1, 0, 1, 0, 300, 1, 1, 1, 1, 0, 1, 1, 0, 1, 1, 300, 1, 1, 1, 1, 0, 1, 1, 1, 1, 0, 300, 1, 1, 1, 1, 0, 1, 1, 1, 1, 1, 300, 1, 1, 1, 1, 1, 0, 0, 0, 0, 1, 300, 1, 1, 1, 1, 1, 0, 0, 0, 1, 0, 300, 1, 1, 1, 1, 1, 0, 0, 1, 0, 0, 300, 1, 1, 1, 1, 1, 0, 0, 1, 1, 1, 300, 1, 1, 1, 1, 1, 0, 1, 0, 0, 0, 300, 1, 1, 1, 1, 1, 0, 1, 0, 1, 1, 300, 1, 1, 1, 1, 1, 0, 1, 1, 0, 1, 300, 1, 1, 1, 1, 1, 0, 1, 1, 1, 0, 300, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 300, 1, 1, 1, 1, 1, 1, 0, 0, 1, 1, 300, 1, 1, 1, 1, 1, 1, 0, 1, 0, 1, 300, 1, 1, 1, 1, 1, 1, 0, 1, 1, 0, 300, 1, 1, 1, 1, 1, 1, 1, 0, 0, 1, 300, 1, 1, 1, 1, 1, 1, 1, 0, 1, 0, 300, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 300, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 300]);
