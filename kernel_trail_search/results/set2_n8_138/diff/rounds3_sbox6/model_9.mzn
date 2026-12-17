% ==============================================================================
% Mo hinh quy hoach rang buoc (MiniZinc) tim vet VI SAI
% Bo tham so: Bo 2 - Lop moi n8 = 138 + Top #1 R_e = R_w
% Trang thai: 5 hang x 64 cot = 320 bit
% Tham so   : R_e = R_w = (0, 43, 44, 26, 33)
%             R_theta   = (11, 1, 38, 9, 24, 46, 48, 54)
% Ghi chu   : Bang DDT cua S-box chi (5 bit) duoc noi vao cuoi file nay.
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
% 1. Tang phi tuyen chi: 64 S-box 5 bit song song (rang buoc bang DDT)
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
    int_search(row(sboxes,2), random_order, indomain_min, complete),
    int_search(row(sboxes,1), random_order, indomain_min, complete),
    int_search(row(sboxes,0), random_order, indomain_min, complete),
    int_search(array1d(prb), occurrence, indomain_min, complete)]);

constraint forall(k in 0..R, j in 0..63) (sboxes[k,j] = checkActive([statestart[k,i,j] | i in 0..4]));

solve :: restart_constant(10000)
:: search_ann minimize obj;

% ------------------------------------------------------------------------------
% 6. Cac ham va vi tu ho tro (dich vong, XOR nhieu mang, kiem tra S-box tich cuc)
% ------------------------------------------------------------------------------
function array[0..wordsize-1] of var 0..1: RRot(array[0..(wordsize-1)] of var 0..1: X, int: val)=
array1d(0..wordsize-1, [X[(j+val) mod wordsize] | j in 0..wordsize-1]);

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

array [1..317, 1..11] of int : DDT = array2d(1..317,1..11,[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 200, 0, 0, 0, 0, 1, 0, 0, 0, 1, 1, 200, 0, 0, 0, 0, 1, 0, 0, 1, 0, 1, 200, 0, 0, 0, 0, 1, 0, 0, 1, 1, 1, 200, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 200, 0, 0, 0, 1, 0, 0, 0, 1, 1, 0, 200, 0, 0, 0, 1, 0, 0, 1, 0, 1, 0, 200, 0, 0, 0, 1, 0, 0, 1, 1, 1, 0, 200, 0, 0, 0, 1, 1, 0, 0, 0, 0, 1, 300, 0, 0, 0, 1, 1, 0, 0, 0, 1, 1, 300, 0, 0, 0, 1, 1, 0, 0, 1, 0, 1, 300, 0, 0, 0, 1, 1, 0, 0, 1, 1, 1, 300, 0, 0, 0, 1, 1, 0, 1, 0, 0, 1, 300, 0, 0, 0, 1, 1, 0, 1, 0, 1, 1, 300, 0, 0, 0, 1, 1, 0, 1, 1, 0, 1, 300, 0, 0, 0, 1, 1, 0, 1, 1, 1, 1, 300, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 200, 0, 0, 1, 0, 0, 0, 1, 1, 0, 0, 200, 0, 0, 1, 0, 0, 1, 0, 1, 0, 0, 200, 0, 0, 1, 0, 0, 1, 1, 1, 0, 0, 200, 0, 0, 1, 0, 1, 0, 0, 0, 0, 1, 300, 0, 0, 1, 0, 1, 0, 0, 0, 1, 1, 300, 0, 0, 1, 0, 1, 0, 1, 1, 0, 1, 300, 0, 0, 1, 0, 1, 0, 1, 1, 1, 1, 300, 0, 0, 1, 0, 1, 1, 0, 0, 0, 1, 300, 0, 0, 1, 0, 1, 1, 0, 0, 1, 1, 300, 0, 0, 1, 0, 1, 1, 1, 1, 0, 1, 300, 0, 0, 1, 0, 1, 1, 1, 1, 1, 1, 300, 0, 0, 1, 1, 0, 0, 0, 0, 1, 0, 300, 0, 0, 1, 1, 0, 0, 0, 1, 1, 0, 300, 0, 0, 1, 1, 0, 0, 1, 0, 1, 0, 300, 0, 0, 1, 1, 0, 0, 1, 1, 1, 0, 300, 0, 0, 1, 1, 0, 1, 0, 0, 1, 0, 300, 0, 0, 1, 1, 0, 1, 0, 1, 1, 0, 300, 0, 0, 1, 1, 0, 1, 1, 0, 1, 0, 300, 0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 300, 0, 0, 1, 1, 1, 0, 0, 0, 0, 1, 400, 0, 0, 1, 1, 1, 0, 0, 0, 1, 1, 400, 0, 0, 1, 1, 1, 0, 0, 1, 0, 1, 400, 0, 0, 1, 1, 1, 0, 0, 1, 1, 1, 400, 0, 0, 1, 1, 1, 0, 1, 0, 0, 1, 400, 0, 0, 1, 1, 1, 0, 1, 0, 1, 1, 400, 0, 0, 1, 1, 1, 0, 1, 1, 0, 1, 400, 0, 0, 1, 1, 1, 0, 1, 1, 1, 1, 400, 0, 0, 1, 1, 1, 1, 0, 0, 0, 1, 400, 0, 0, 1, 1, 1, 1, 0, 0, 1, 1, 400, 0, 0, 1, 1, 1, 1, 0, 1, 0, 1, 400, 0, 0, 1, 1, 1, 1, 0, 1, 1, 1, 400, 0, 0, 1, 1, 1, 1, 1, 0, 0, 1, 400, 0, 0, 1, 1, 1, 1, 1, 0, 1, 1, 400, 0, 0, 1, 1, 1, 1, 1, 1, 0, 1, 400, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 400, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 200, 0, 1, 0, 0, 0, 0, 1, 0, 0, 1, 200, 0, 1, 0, 0, 0, 1, 1, 0, 0, 0, 200, 0, 1, 0, 0, 0, 1, 1, 0, 0, 1, 200, 0, 1, 0, 0, 1, 0, 1, 0, 0, 0, 300, 0, 1, 0, 0, 1, 0, 1, 0, 1, 1, 300, 0, 1, 0, 0, 1, 0, 1, 1, 0, 0, 300, 0, 1, 0, 0, 1, 0, 1, 1, 1, 1, 300, 0, 1, 0, 0, 1, 1, 1, 0, 0, 0, 300, 0, 1, 0, 0, 1, 1, 1, 0, 1, 1, 300, 0, 1, 0, 0, 1, 1, 1, 1, 0, 0, 300, 0, 1, 0, 0, 1, 1, 1, 1, 1, 1, 300, 0, 1, 0, 1, 0, 0, 0, 0, 1, 0, 300, 0, 1, 0, 1, 0, 0, 0, 0, 1, 1, 300, 0, 1, 0, 1, 0, 0, 0, 1, 1, 0, 300, 0, 1, 0, 1, 0, 0, 0, 1, 1, 1, 300, 0, 1, 0, 1, 0, 1, 1, 0, 1, 0, 300, 0, 1, 0, 1, 0, 1, 1, 0, 1, 1, 300, 0, 1, 0, 1, 0, 1, 1, 1, 1, 0, 300, 0, 1, 0, 1, 0, 1, 1, 1, 1, 1, 300, 0, 1, 0, 1, 1, 0, 0, 0, 0, 1, 300, 0, 1, 0, 1, 1, 0, 0, 0, 1, 0, 300, 0, 1, 0, 1, 1, 0, 0, 1, 0, 1, 300, 0, 1, 0, 1, 1, 0, 0, 1, 1, 0, 300, 0, 1, 0, 1, 1, 1, 1, 0, 0, 1, 300, 0, 1, 0, 1, 1, 1, 1, 0, 1, 0, 300, 0, 1, 0, 1, 1, 1, 1, 1, 0, 1, 300, 0, 1, 0, 1, 1, 1, 1, 1, 1, 0, 300, 0, 1, 1, 0, 0, 0, 0, 1, 0, 0, 300, 0, 1, 1, 0, 0, 0, 0, 1, 0, 1, 300, 0, 1, 1, 0, 0, 0, 1, 1, 0, 0, 300, 0, 1, 1, 0, 0, 0, 1, 1, 0, 1, 300, 0, 1, 1, 0, 0, 1, 0, 1, 0, 0, 300, 0, 1, 1, 0, 0, 1, 0, 1, 0, 1, 300, 0, 1, 1, 0, 0, 1, 1, 1, 0, 0, 300, 0, 1, 1, 0, 0, 1, 1, 1, 0, 1, 300, 0, 1, 1, 0, 1, 0, 0, 1, 0, 0, 300, 0, 1, 1, 0, 1, 0, 0, 1, 1, 1, 300, 0, 1, 1, 0, 1, 0, 1, 0, 0, 0, 300, 0, 1, 1, 0, 1, 0, 1, 0, 1, 1, 300, 0, 1, 1, 0, 1, 1, 0, 1, 0, 0, 300, 0, 1, 1, 0, 1, 1, 0, 1, 1, 1, 300, 0, 1, 1, 0, 1, 1, 1, 0, 0, 0, 300, 0, 1, 1, 0, 1, 1, 1, 0, 1, 1, 300, 0, 1, 1, 1, 0, 0, 0, 0, 1, 0, 400, 0, 1, 1, 1, 0, 0, 0, 0, 1, 1, 400, 0, 1, 1, 1, 0, 0, 0, 1, 1, 0, 400, 0, 1, 1, 1, 0, 0, 0, 1, 1, 1, 400, 0, 1, 1, 1, 0, 0, 1, 0, 1, 0, 400, 0, 1, 1, 1, 0, 0, 1, 0, 1, 1, 400, 0, 1, 1, 1, 0, 0, 1, 1, 1, 0, 400, 0, 1, 1, 1, 0, 0, 1, 1, 1, 1, 400, 0, 1, 1, 1, 0, 1, 0, 0, 1, 0, 400, 0, 1, 1, 1, 0, 1, 0, 0, 1, 1, 400, 0, 1, 1, 1, 0, 1, 0, 1, 1, 0, 400, 0, 1, 1, 1, 0, 1, 0, 1, 1, 1, 400, 0, 1, 1, 1, 0, 1, 1, 0, 1, 0, 400, 0, 1, 1, 1, 0, 1, 1, 0, 1, 1, 400, 0, 1, 1, 1, 0, 1, 1, 1, 1, 0, 400, 0, 1, 1, 1, 0, 1, 1, 1, 1, 1, 400, 0, 1, 1, 1, 1, 0, 0, 0, 0, 1, 400, 0, 1, 1, 1, 1, 0, 0, 0, 1, 0, 400, 0, 1, 1, 1, 1, 0, 0, 1, 0, 1, 400, 0, 1, 1, 1, 1, 0, 0, 1, 1, 0, 400, 0, 1, 1, 1, 1, 0, 1, 0, 0, 1, 400, 0, 1, 1, 1, 1, 0, 1, 0, 1, 0, 400, 0, 1, 1, 1, 1, 0, 1, 1, 0, 1, 400, 0, 1, 1, 1, 1, 0, 1, 1, 1, 0, 400, 0, 1, 1, 1, 1, 1, 0, 0, 0, 1, 400, 0, 1, 1, 1, 1, 1, 0, 0, 1, 0, 400, 0, 1, 1, 1, 1, 1, 0, 1, 0, 1, 400, 0, 1, 1, 1, 1, 1, 0, 1, 1, 0, 400, 0, 1, 1, 1, 1, 1, 1, 0, 0, 1, 400, 0, 1, 1, 1, 1, 1, 1, 0, 1, 0, 400, 0, 1, 1, 1, 1, 1, 1, 1, 0, 1, 400, 0, 1, 1, 1, 1, 1, 1, 1, 1, 0, 400, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 200, 1, 0, 0, 0, 0, 1, 0, 0, 0, 1, 200, 1, 0, 0, 0, 0, 1, 0, 0, 1, 0, 200, 1, 0, 0, 0, 0, 1, 0, 0, 1, 1, 200, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0, 300, 1, 0, 0, 0, 1, 1, 0, 0, 0, 1, 300, 1, 0, 0, 0, 1, 1, 0, 0, 1, 0, 300, 1, 0, 0, 0, 1, 1, 0, 0, 1, 1, 300, 1, 0, 0, 0, 1, 1, 0, 1, 0, 0, 300, 1, 0, 0, 0, 1, 1, 0, 1, 0, 1, 300, 1, 0, 0, 0, 1, 1, 0, 1, 1, 0, 300, 1, 0, 0, 0, 1, 1, 0, 1, 1, 1, 300, 1, 0, 0, 1, 0, 1, 0, 0, 0, 0, 300, 1, 0, 0, 1, 0, 1, 0, 0, 0, 1, 300, 1, 0, 0, 1, 0, 1, 0, 1, 1, 0, 300, 1, 0, 0, 1, 0, 1, 0, 1, 1, 1, 300, 1, 0, 0, 1, 0, 1, 1, 0, 0, 0, 300, 1, 0, 0, 1, 0, 1, 1, 0, 0, 1, 300, 1, 0, 0, 1, 0, 1, 1, 1, 1, 0, 300, 1, 0, 0, 1, 0, 1, 1, 1, 1, 1, 300, 1, 0, 0, 1, 1, 1, 0, 0, 0, 0, 400, 1, 0, 0, 1, 1, 1, 0, 0, 0, 1, 400, 1, 0, 0, 1, 1, 1, 0, 0, 1, 0, 400, 1, 0, 0, 1, 1, 1, 0, 0, 1, 1, 400, 1, 0, 0, 1, 1, 1, 0, 1, 0, 0, 400, 1, 0, 0, 1, 1, 1, 0, 1, 0, 1, 400, 1, 0, 0, 1, 1, 1, 0, 1, 1, 0, 400, 1, 0, 0, 1, 1, 1, 0, 1, 1, 1, 400, 1, 0, 0, 1, 1, 1, 1, 0, 0, 0, 400, 1, 0, 0, 1, 1, 1, 1, 0, 0, 1, 400, 1, 0, 0, 1, 1, 1, 1, 0, 1, 0, 400, 1, 0, 0, 1, 1, 1, 1, 0, 1, 1, 400, 1, 0, 0, 1, 1, 1, 1, 1, 0, 0, 400, 1, 0, 0, 1, 1, 1, 1, 1, 0, 1, 400, 1, 0, 0, 1, 1, 1, 1, 1, 1, 0, 400, 1, 0, 0, 1, 1, 1, 1, 1, 1, 1, 400, 1, 0, 1, 0, 0, 0, 0, 1, 0, 0, 300, 1, 0, 1, 0, 0, 0, 0, 1, 1, 0, 300, 1, 0, 1, 0, 0, 0, 1, 1, 0, 0, 300, 1, 0, 1, 0, 0, 0, 1, 1, 1, 0, 300, 1, 0, 1, 0, 0, 1, 0, 1, 0, 1, 300, 1, 0, 1, 0, 0, 1, 0, 1, 1, 1, 300, 1, 0, 1, 0, 0, 1, 1, 1, 0, 1, 300, 1, 0, 1, 0, 0, 1, 1, 1, 1, 1, 300, 1, 0, 1, 0, 1, 0, 0, 0, 0, 1, 300, 1, 0, 1, 0, 1, 0, 0, 0, 1, 1, 300, 1, 0, 1, 0, 1, 0, 1, 1, 0, 1, 300, 1, 0, 1, 0, 1, 0, 1, 1, 1, 1, 300, 1, 0, 1, 0, 1, 1, 0, 0, 0, 0, 300, 1, 0, 1, 0, 1, 1, 0, 0, 1, 0, 300, 1, 0, 1, 0, 1, 1, 1, 1, 0, 0, 300, 1, 0, 1, 0, 1, 1, 1, 1, 1, 0, 300, 1, 0, 1, 1, 0, 0, 0, 0, 1, 0, 300, 1, 0, 1, 1, 0, 0, 0, 1, 0, 0, 300, 1, 0, 1, 1, 0, 0, 1, 0, 1, 0, 300, 1, 0, 1, 1, 0, 0, 1, 1, 0, 0, 300, 1, 0, 1, 1, 0, 1, 0, 0, 1, 1, 300, 1, 0, 1, 1, 0, 1, 0, 1, 0, 1, 300, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 300, 1, 0, 1, 1, 0, 1, 1, 1, 0, 1, 300, 1, 0, 1, 1, 1, 0, 0, 0, 0, 1, 400, 1, 0, 1, 1, 1, 0, 0, 0, 1, 1, 400, 1, 0, 1, 1, 1, 0, 0, 1, 0, 1, 400, 1, 0, 1, 1, 1, 0, 0, 1, 1, 1, 400, 1, 0, 1, 1, 1, 0, 1, 0, 0, 1, 400, 1, 0, 1, 1, 1, 0, 1, 0, 1, 1, 400, 1, 0, 1, 1, 1, 0, 1, 1, 0, 1, 400, 1, 0, 1, 1, 1, 0, 1, 1, 1, 1, 400, 1, 0, 1, 1, 1, 1, 0, 0, 0, 0, 400, 1, 0, 1, 1, 1, 1, 0, 0, 1, 0, 400, 1, 0, 1, 1, 1, 1, 0, 1, 0, 0, 400, 1, 0, 1, 1, 1, 1, 0, 1, 1, 0, 400, 1, 0, 1, 1, 1, 1, 1, 0, 0, 0, 400, 1, 0, 1, 1, 1, 1, 1, 0, 1, 0, 400, 1, 0, 1, 1, 1, 1, 1, 1, 0, 0, 400, 1, 0, 1, 1, 1, 1, 1, 1, 1, 0, 400, 1, 1, 0, 0, 0, 0, 1, 0, 0, 0, 300, 1, 1, 0, 0, 0, 0, 1, 0, 0, 1, 300, 1, 1, 0, 0, 0, 0, 1, 0, 1, 0, 300, 1, 1, 0, 0, 0, 0, 1, 0, 1, 1, 300, 1, 1, 0, 0, 0, 1, 1, 0, 0, 0, 300, 1, 1, 0, 0, 0, 1, 1, 0, 0, 1, 300, 1, 1, 0, 0, 0, 1, 1, 0, 1, 0, 300, 1, 1, 0, 0, 0, 1, 1, 0, 1, 1, 300, 1, 1, 0, 0, 1, 0, 1, 0, 0, 0, 400, 1, 1, 0, 0, 1, 0, 1, 0, 0, 1, 400, 1, 1, 0, 0, 1, 0, 1, 0, 1, 0, 400, 1, 1, 0, 0, 1, 0, 1, 0, 1, 1, 400, 1, 1, 0, 0, 1, 0, 1, 1, 0, 0, 400, 1, 1, 0, 0, 1, 0, 1, 1, 0, 1, 400, 1, 1, 0, 0, 1, 0, 1, 1, 1, 0, 400, 1, 1, 0, 0, 1, 0, 1, 1, 1, 1, 400, 1, 1, 0, 0, 1, 1, 1, 0, 0, 0, 400, 1, 1, 0, 0, 1, 1, 1, 0, 0, 1, 400, 1, 1, 0, 0, 1, 1, 1, 0, 1, 0, 400, 1, 1, 0, 0, 1, 1, 1, 0, 1, 1, 400, 1, 1, 0, 0, 1, 1, 1, 1, 0, 0, 400, 1, 1, 0, 0, 1, 1, 1, 1, 0, 1, 400, 1, 1, 0, 0, 1, 1, 1, 1, 1, 0, 400, 1, 1, 0, 0, 1, 1, 1, 1, 1, 1, 400, 1, 1, 0, 1, 0, 0, 1, 0, 0, 0, 300, 1, 1, 0, 1, 0, 0, 1, 0, 0, 1, 300, 1, 1, 0, 1, 0, 0, 1, 1, 1, 0, 300, 1, 1, 0, 1, 0, 0, 1, 1, 1, 1, 300, 1, 1, 0, 1, 0, 1, 0, 0, 0, 0, 300, 1, 1, 0, 1, 0, 1, 0, 0, 0, 1, 300, 1, 1, 0, 1, 0, 1, 0, 1, 1, 0, 300, 1, 1, 0, 1, 0, 1, 0, 1, 1, 1, 300, 1, 1, 0, 1, 1, 0, 1, 0, 0, 0, 400, 1, 1, 0, 1, 1, 0, 1, 0, 0, 1, 400, 1, 1, 0, 1, 1, 0, 1, 0, 1, 0, 400, 1, 1, 0, 1, 1, 0, 1, 0, 1, 1, 400, 1, 1, 0, 1, 1, 0, 1, 1, 0, 0, 400, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 400, 1, 1, 0, 1, 1, 0, 1, 1, 1, 0, 400, 1, 1, 0, 1, 1, 0, 1, 1, 1, 1, 400, 1, 1, 0, 1, 1, 1, 0, 0, 0, 0, 400, 1, 1, 0, 1, 1, 1, 0, 0, 0, 1, 400, 1, 1, 0, 1, 1, 1, 0, 0, 1, 0, 400, 1, 1, 0, 1, 1, 1, 0, 0, 1, 1, 400, 1, 1, 0, 1, 1, 1, 0, 1, 0, 0, 400, 1, 1, 0, 1, 1, 1, 0, 1, 0, 1, 400, 1, 1, 0, 1, 1, 1, 0, 1, 1, 0, 400, 1, 1, 0, 1, 1, 1, 0, 1, 1, 1, 400, 1, 1, 1, 0, 0, 0, 0, 1, 0, 0, 400, 1, 1, 1, 0, 0, 0, 0, 1, 0, 1, 400, 1, 1, 1, 0, 0, 0, 0, 1, 1, 0, 400, 1, 1, 1, 0, 0, 0, 0, 1, 1, 1, 400, 1, 1, 1, 0, 0, 0, 1, 1, 0, 0, 400, 1, 1, 1, 0, 0, 0, 1, 1, 0, 1, 400, 1, 1, 1, 0, 0, 0, 1, 1, 1, 0, 400, 1, 1, 1, 0, 0, 0, 1, 1, 1, 1, 400, 1, 1, 1, 0, 0, 1, 0, 1, 0, 0, 400, 1, 1, 1, 0, 0, 1, 0, 1, 0, 1, 400, 1, 1, 1, 0, 0, 1, 0, 1, 1, 0, 400, 1, 1, 1, 0, 0, 1, 0, 1, 1, 1, 400, 1, 1, 1, 0, 0, 1, 1, 1, 0, 0, 400, 1, 1, 1, 0, 0, 1, 1, 1, 0, 1, 400, 1, 1, 1, 0, 0, 1, 1, 1, 1, 0, 400, 1, 1, 1, 0, 0, 1, 1, 1, 1, 1, 400, 1, 1, 1, 0, 1, 0, 0, 1, 0, 0, 400, 1, 1, 1, 0, 1, 0, 0, 1, 0, 1, 400, 1, 1, 1, 0, 1, 0, 0, 1, 1, 0, 400, 1, 1, 1, 0, 1, 0, 0, 1, 1, 1, 400, 1, 1, 1, 0, 1, 0, 1, 0, 0, 0, 400, 1, 1, 1, 0, 1, 0, 1, 0, 0, 1, 400, 1, 1, 1, 0, 1, 0, 1, 0, 1, 0, 400, 1, 1, 1, 0, 1, 0, 1, 0, 1, 1, 400, 1, 1, 1, 0, 1, 1, 0, 1, 0, 0, 400, 1, 1, 1, 0, 1, 1, 0, 1, 0, 1, 400, 1, 1, 1, 0, 1, 1, 0, 1, 1, 0, 400, 1, 1, 1, 0, 1, 1, 0, 1, 1, 1, 400, 1, 1, 1, 0, 1, 1, 1, 0, 0, 0, 400, 1, 1, 1, 0, 1, 1, 1, 0, 0, 1, 400, 1, 1, 1, 0, 1, 1, 1, 0, 1, 0, 400, 1, 1, 1, 0, 1, 1, 1, 0, 1, 1, 400, 1, 1, 1, 1, 0, 0, 0, 0, 1, 0, 400, 1, 1, 1, 1, 0, 0, 0, 0, 1, 1, 400, 1, 1, 1, 1, 0, 0, 0, 1, 0, 0, 400, 1, 1, 1, 1, 0, 0, 0, 1, 0, 1, 400, 1, 1, 1, 1, 0, 0, 1, 0, 1, 0, 400, 1, 1, 1, 1, 0, 0, 1, 0, 1, 1, 400, 1, 1, 1, 1, 0, 0, 1, 1, 0, 0, 400, 1, 1, 1, 1, 0, 0, 1, 1, 0, 1, 400, 1, 1, 1, 1, 0, 1, 0, 0, 1, 0, 400, 1, 1, 1, 1, 0, 1, 0, 0, 1, 1, 400, 1, 1, 1, 1, 0, 1, 0, 1, 0, 0, 400, 1, 1, 1, 1, 0, 1, 0, 1, 0, 1, 400, 1, 1, 1, 1, 0, 1, 1, 0, 1, 0, 400, 1, 1, 1, 1, 0, 1, 1, 0, 1, 1, 400, 1, 1, 1, 1, 0, 1, 1, 1, 0, 0, 400, 1, 1, 1, 1, 0, 1, 1, 1, 0, 1, 400, 1, 1, 1, 1, 1, 0, 0, 0, 0, 1, 400, 1, 1, 1, 1, 1, 0, 0, 0, 1, 0, 400, 1, 1, 1, 1, 1, 0, 0, 1, 0, 0, 400, 1, 1, 1, 1, 1, 0, 0, 1, 1, 1, 400, 1, 1, 1, 1, 1, 0, 1, 0, 0, 0, 400, 1, 1, 1, 1, 1, 0, 1, 0, 1, 1, 400, 1, 1, 1, 1, 1, 0, 1, 1, 0, 1, 400, 1, 1, 1, 1, 1, 0, 1, 1, 1, 0, 400, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 400, 1, 1, 1, 1, 1, 1, 0, 0, 1, 1, 400, 1, 1, 1, 1, 1, 1, 0, 1, 0, 1, 400, 1, 1, 1, 1, 1, 1, 0, 1, 1, 0, 400, 1, 1, 1, 1, 1, 1, 1, 0, 0, 1, 400, 1, 1, 1, 1, 1, 1, 1, 0, 1, 0, 400, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 400, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 400]);
constraint stateend[0,0,0] = 0;
constraint stateend[0,0,1] = 0;
constraint stateend[0,0,2] = 0;
constraint stateend[0,0,3] = 0;
constraint stateend[0,0,4] = 0;
constraint stateend[0,0,5] = 0;
constraint stateend[0,0,6] = 0;
constraint stateend[0,0,7] = 0;
constraint stateend[0,0,8] = 0;
constraint stateend[0,0,9] = 0;
constraint stateend[0,0,10] = 0;
constraint stateend[0,0,11] = 0;
constraint stateend[0,0,12] = 0;
constraint stateend[0,0,13] = 0;
constraint stateend[0,0,14] = 0;
constraint stateend[0,0,15] = 0;
constraint stateend[0,0,16] = 0;
constraint stateend[0,0,17] = 0;
constraint stateend[0,0,18] = 0;
constraint stateend[0,0,19] = 0;
constraint stateend[0,0,20] = 0;
constraint stateend[0,0,21] = 0;
constraint stateend[0,0,22] = 0;
constraint stateend[0,0,23] = 0;
constraint stateend[0,0,24] = 0;
constraint stateend[0,0,25] = 0;
constraint stateend[0,0,26] = 0;
constraint stateend[0,0,27] = 0;
constraint stateend[0,0,28] = 0;
constraint stateend[0,0,29] = 0;
constraint stateend[0,0,30] = 0;
constraint stateend[0,0,31] = 0;
constraint stateend[0,0,32] = 0;
constraint stateend[0,0,33] = 0;
constraint stateend[0,0,34] = 0;
constraint stateend[0,0,35] = 0;
constraint stateend[0,0,36] = 0;
constraint stateend[0,0,37] = 0;
constraint stateend[0,0,38] = 0;
constraint stateend[0,0,39] = 0;
constraint stateend[0,0,40] = 0;
constraint stateend[0,0,41] = 0;
constraint stateend[0,0,42] = 0;
constraint stateend[0,0,43] = 0;
constraint stateend[0,0,44] = 0;
constraint stateend[0,0,45] = 0;
constraint stateend[0,0,46] = 0;
constraint stateend[0,0,47] = 0;
constraint stateend[0,0,48] = 0;
constraint stateend[0,0,49] = 0;
constraint stateend[0,0,50] = 0;
constraint stateend[0,0,51] = 0;
constraint stateend[0,0,52] = 0;
constraint stateend[0,0,53] = 0;
constraint stateend[0,0,54] = 0;
constraint stateend[0,0,55] = 0;
constraint stateend[0,0,56] = 0;
constraint stateend[0,0,57] = 0;
constraint stateend[0,0,58] = 0;
constraint stateend[0,0,59] = 0;
constraint stateend[0,0,60] = 0;
constraint stateend[0,0,61] = 0;
constraint stateend[0,0,62] = 0;
constraint stateend[0,0,63] = 0;
constraint stateend[0,1,0] = 0;
constraint stateend[0,1,1] = 0;
constraint stateend[0,1,2] = 0;
constraint stateend[0,1,3] = 0;
constraint stateend[0,1,4] = 0;
constraint stateend[0,1,5] = 0;
constraint stateend[0,1,6] = 0;
constraint stateend[0,1,7] = 0;
constraint stateend[0,1,8] = 0;
constraint stateend[0,1,9] = 0;
constraint stateend[0,1,10] = 0;
constraint stateend[0,1,11] = 0;
constraint stateend[0,1,12] = 0;
constraint stateend[0,1,13] = 0;
constraint stateend[0,1,14] = 0;
constraint stateend[0,1,15] = 0;
constraint stateend[0,1,16] = 0;
constraint stateend[0,1,17] = 0;
constraint stateend[0,1,18] = 0;
constraint stateend[0,1,19] = 0;
constraint stateend[0,1,20] = 0;
constraint stateend[0,1,21] = 0;
constraint stateend[0,1,22] = 0;
constraint stateend[0,1,23] = 0;
constraint stateend[0,1,24] = 0;
constraint stateend[0,1,25] = 0;
constraint stateend[0,1,26] = 0;
constraint stateend[0,1,27] = 0;
constraint stateend[0,1,28] = 0;
constraint stateend[0,1,29] = 0;
constraint stateend[0,1,30] = 0;
constraint stateend[0,1,31] = 0;
constraint stateend[0,1,32] = 0;
constraint stateend[0,1,33] = 0;
constraint stateend[0,1,34] = 0;
constraint stateend[0,1,35] = 0;
constraint stateend[0,1,36] = 0;
constraint stateend[0,1,37] = 0;
constraint stateend[0,1,38] = 0;
constraint stateend[0,1,39] = 0;
constraint stateend[0,1,40] = 0;
constraint stateend[0,1,41] = 0;
constraint stateend[0,1,42] = 0;
constraint stateend[0,1,43] = 1;
constraint stateend[0,1,44] = 0;
constraint stateend[0,1,45] = 0;
constraint stateend[0,1,46] = 0;
constraint stateend[0,1,47] = 0;
constraint stateend[0,1,48] = 0;
constraint stateend[0,1,49] = 0;
constraint stateend[0,1,50] = 0;
constraint stateend[0,1,51] = 1;
constraint stateend[0,1,52] = 0;
constraint stateend[0,1,53] = 0;
constraint stateend[0,1,54] = 0;
constraint stateend[0,1,55] = 0;
constraint stateend[0,1,56] = 0;
constraint stateend[0,1,57] = 0;
constraint stateend[0,1,58] = 0;
constraint stateend[0,1,59] = 0;
constraint stateend[0,1,60] = 0;
constraint stateend[0,1,61] = 0;
constraint stateend[0,1,62] = 0;
constraint stateend[0,1,63] = 0;
constraint stateend[0,2,0] = 0;
constraint stateend[0,2,1] = 0;
constraint stateend[0,2,2] = 0;
constraint stateend[0,2,3] = 0;
constraint stateend[0,2,4] = 0;
constraint stateend[0,2,5] = 0;
constraint stateend[0,2,6] = 0;
constraint stateend[0,2,7] = 0;
constraint stateend[0,2,8] = 0;
constraint stateend[0,2,9] = 0;
constraint stateend[0,2,10] = 1;
constraint stateend[0,2,11] = 0;
constraint stateend[0,2,12] = 0;
constraint stateend[0,2,13] = 0;
constraint stateend[0,2,14] = 0;
constraint stateend[0,2,15] = 0;
constraint stateend[0,2,16] = 0;
constraint stateend[0,2,17] = 0;
constraint stateend[0,2,18] = 0;
constraint stateend[0,2,19] = 0;
constraint stateend[0,2,20] = 0;
constraint stateend[0,2,21] = 0;
constraint stateend[0,2,22] = 0;
constraint stateend[0,2,23] = 0;
constraint stateend[0,2,24] = 0;
constraint stateend[0,2,25] = 0;
constraint stateend[0,2,26] = 0;
constraint stateend[0,2,27] = 0;
constraint stateend[0,2,28] = 0;
constraint stateend[0,2,29] = 0;
constraint stateend[0,2,30] = 0;
constraint stateend[0,2,31] = 0;
constraint stateend[0,2,32] = 0;
constraint stateend[0,2,33] = 0;
constraint stateend[0,2,34] = 0;
constraint stateend[0,2,35] = 0;
constraint stateend[0,2,36] = 0;
constraint stateend[0,2,37] = 0;
constraint stateend[0,2,38] = 0;
constraint stateend[0,2,39] = 0;
constraint stateend[0,2,40] = 0;
constraint stateend[0,2,41] = 0;
constraint stateend[0,2,42] = 0;
constraint stateend[0,2,43] = 0;
constraint stateend[0,2,44] = 1;
constraint stateend[0,2,45] = 0;
constraint stateend[0,2,46] = 0;
constraint stateend[0,2,47] = 0;
constraint stateend[0,2,48] = 0;
constraint stateend[0,2,49] = 0;
constraint stateend[0,2,50] = 0;
constraint stateend[0,2,51] = 0;
constraint stateend[0,2,52] = 0;
constraint stateend[0,2,53] = 0;
constraint stateend[0,2,54] = 0;
constraint stateend[0,2,55] = 0;
constraint stateend[0,2,56] = 0;
constraint stateend[0,2,57] = 0;
constraint stateend[0,2,58] = 0;
constraint stateend[0,2,59] = 0;
constraint stateend[0,2,60] = 0;
constraint stateend[0,2,61] = 0;
constraint stateend[0,2,62] = 0;
constraint stateend[0,2,63] = 0;
constraint stateend[0,3,0] = 0;
constraint stateend[0,3,1] = 0;
constraint stateend[0,3,2] = 0;
constraint stateend[0,3,3] = 0;
constraint stateend[0,3,4] = 0;
constraint stateend[0,3,5] = 0;
constraint stateend[0,3,6] = 0;
constraint stateend[0,3,7] = 0;
constraint stateend[0,3,8] = 0;
constraint stateend[0,3,9] = 0;
constraint stateend[0,3,10] = 0;
constraint stateend[0,3,11] = 0;
constraint stateend[0,3,12] = 0;
constraint stateend[0,3,13] = 0;
constraint stateend[0,3,14] = 0;
constraint stateend[0,3,15] = 0;
constraint stateend[0,3,16] = 0;
constraint stateend[0,3,17] = 0;
constraint stateend[0,3,18] = 0;
constraint stateend[0,3,19] = 0;
constraint stateend[0,3,20] = 0;
constraint stateend[0,3,21] = 0;
constraint stateend[0,3,22] = 0;
constraint stateend[0,3,23] = 0;
constraint stateend[0,3,24] = 0;
constraint stateend[0,3,25] = 0;
constraint stateend[0,3,26] = 0;
constraint stateend[0,3,27] = 0;
constraint stateend[0,3,28] = 0;
constraint stateend[0,3,29] = 0;
constraint stateend[0,3,30] = 0;
constraint stateend[0,3,31] = 0;
constraint stateend[0,3,32] = 0;
constraint stateend[0,3,33] = 0;
constraint stateend[0,3,34] = 0;
constraint stateend[0,3,35] = 0;
constraint stateend[0,3,36] = 0;
constraint stateend[0,3,37] = 0;
constraint stateend[0,3,38] = 0;
constraint stateend[0,3,39] = 0;
constraint stateend[0,3,40] = 0;
constraint stateend[0,3,41] = 0;
constraint stateend[0,3,42] = 0;
constraint stateend[0,3,43] = 0;
constraint stateend[0,3,44] = 0;
constraint stateend[0,3,45] = 0;
constraint stateend[0,3,46] = 0;
constraint stateend[0,3,47] = 0;
constraint stateend[0,3,48] = 0;
constraint stateend[0,3,49] = 0;
constraint stateend[0,3,50] = 0;
constraint stateend[0,3,51] = 0;
constraint stateend[0,3,52] = 0;
constraint stateend[0,3,53] = 0;
constraint stateend[0,3,54] = 0;
constraint stateend[0,3,55] = 0;
constraint stateend[0,3,56] = 0;
constraint stateend[0,3,57] = 0;
constraint stateend[0,3,58] = 0;
constraint stateend[0,3,59] = 0;
constraint stateend[0,3,60] = 0;
constraint stateend[0,3,61] = 0;
constraint stateend[0,3,62] = 0;
constraint stateend[0,3,63] = 0;
constraint stateend[0,4,0] = 0;
constraint stateend[0,4,1] = 0;
constraint stateend[0,4,2] = 0;
constraint stateend[0,4,3] = 0;
constraint stateend[0,4,4] = 0;
constraint stateend[0,4,5] = 0;
constraint stateend[0,4,6] = 0;
constraint stateend[0,4,7] = 0;
constraint stateend[0,4,8] = 0;
constraint stateend[0,4,9] = 0;
constraint stateend[0,4,10] = 0;
constraint stateend[0,4,11] = 0;
constraint stateend[0,4,12] = 0;
constraint stateend[0,4,13] = 0;
constraint stateend[0,4,14] = 0;
constraint stateend[0,4,15] = 0;
constraint stateend[0,4,16] = 0;
constraint stateend[0,4,17] = 0;
constraint stateend[0,4,18] = 0;
constraint stateend[0,4,19] = 0;
constraint stateend[0,4,20] = 0;
constraint stateend[0,4,21] = 0;
constraint stateend[0,4,22] = 0;
constraint stateend[0,4,23] = 0;
constraint stateend[0,4,24] = 0;
constraint stateend[0,4,25] = 0;
constraint stateend[0,4,26] = 0;
constraint stateend[0,4,27] = 0;
constraint stateend[0,4,28] = 0;
constraint stateend[0,4,29] = 0;
constraint stateend[0,4,30] = 0;
constraint stateend[0,4,31] = 0;
constraint stateend[0,4,32] = 0;
constraint stateend[0,4,33] = 0;
constraint stateend[0,4,34] = 0;
constraint stateend[0,4,35] = 0;
constraint stateend[0,4,36] = 0;
constraint stateend[0,4,37] = 0;
constraint stateend[0,4,38] = 0;
constraint stateend[0,4,39] = 0;
constraint stateend[0,4,40] = 0;
constraint stateend[0,4,41] = 1;
constraint stateend[0,4,42] = 0;
constraint stateend[0,4,43] = 0;
constraint stateend[0,4,44] = 0;
constraint stateend[0,4,45] = 0;
constraint stateend[0,4,46] = 0;
constraint stateend[0,4,47] = 0;
constraint stateend[0,4,48] = 0;
constraint stateend[0,4,49] = 0;
constraint stateend[0,4,50] = 0;
constraint stateend[0,4,51] = 0;
constraint stateend[0,4,52] = 0;
constraint stateend[0,4,53] = 0;
constraint stateend[0,4,54] = 0;
constraint stateend[0,4,55] = 0;
constraint stateend[0,4,56] = 0;
constraint stateend[0,4,57] = 0;
constraint stateend[0,4,58] = 0;
constraint stateend[0,4,59] = 0;
constraint stateend[0,4,60] = 0;
constraint stateend[0,4,61] = 0;
constraint stateend[0,4,62] = 0;
constraint stateend[0,4,63] = 1;
constraint statestart[1,0,0] = 0;
constraint statestart[1,0,1] = 0;
constraint statestart[1,0,2] = 0;
constraint statestart[1,0,3] = 0;
constraint statestart[1,0,4] = 0;
constraint statestart[1,0,5] = 0;
constraint statestart[1,0,6] = 0;
constraint statestart[1,0,7] = 0;
constraint statestart[1,0,8] = 0;
constraint statestart[1,0,9] = 0;
constraint statestart[1,0,10] = 0;
constraint statestart[1,0,11] = 0;
constraint statestart[1,0,12] = 0;
constraint statestart[1,0,13] = 0;
constraint statestart[1,0,14] = 0;
constraint statestart[1,0,15] = 0;
constraint statestart[1,0,16] = 0;
constraint statestart[1,0,17] = 0;
constraint statestart[1,0,18] = 0;
constraint statestart[1,0,19] = 0;
constraint statestart[1,0,20] = 0;
constraint statestart[1,0,21] = 0;
constraint statestart[1,0,22] = 0;
constraint statestart[1,0,23] = 0;
constraint statestart[1,0,24] = 0;
constraint statestart[1,0,25] = 0;
constraint statestart[1,0,26] = 0;
constraint statestart[1,0,27] = 0;
constraint statestart[1,0,28] = 0;
constraint statestart[1,0,29] = 0;
constraint statestart[1,0,30] = 0;
constraint statestart[1,0,31] = 0;
constraint statestart[1,0,32] = 0;
constraint statestart[1,0,33] = 0;
constraint statestart[1,0,34] = 0;
constraint statestart[1,0,35] = 0;
constraint statestart[1,0,36] = 0;
constraint statestart[1,0,37] = 0;
constraint statestart[1,0,38] = 0;
constraint statestart[1,0,39] = 0;
constraint statestart[1,0,40] = 0;
constraint statestart[1,0,41] = 0;
constraint statestart[1,0,42] = 0;
constraint statestart[1,0,43] = 0;
constraint statestart[1,0,44] = 0;
constraint statestart[1,0,45] = 0;
constraint statestart[1,0,46] = 0;
constraint statestart[1,0,47] = 0;
constraint statestart[1,0,48] = 0;
constraint statestart[1,0,49] = 0;
constraint statestart[1,0,50] = 0;
constraint statestart[1,0,51] = 0;
constraint statestart[1,0,52] = 0;
constraint statestart[1,0,53] = 0;
constraint statestart[1,0,54] = 0;
constraint statestart[1,0,55] = 0;
constraint statestart[1,0,56] = 0;
constraint statestart[1,0,57] = 0;
constraint statestart[1,0,58] = 0;
constraint statestart[1,0,59] = 0;
constraint statestart[1,0,60] = 0;
constraint statestart[1,0,61] = 0;
constraint statestart[1,0,62] = 0;
constraint statestart[1,0,63] = 0;
constraint statestart[1,1,0] = 0;
constraint statestart[1,1,1] = 0;
constraint statestart[1,1,2] = 0;
constraint statestart[1,1,3] = 0;
constraint statestart[1,1,4] = 0;
constraint statestart[1,1,5] = 0;
constraint statestart[1,1,6] = 0;
constraint statestart[1,1,7] = 0;
constraint statestart[1,1,8] = 0;
constraint statestart[1,1,9] = 0;
constraint statestart[1,1,10] = 0;
constraint statestart[1,1,11] = 0;
constraint statestart[1,1,12] = 0;
constraint statestart[1,1,13] = 0;
constraint statestart[1,1,14] = 0;
constraint statestart[1,1,15] = 0;
constraint statestart[1,1,16] = 0;
constraint statestart[1,1,17] = 0;
constraint statestart[1,1,18] = 0;
constraint statestart[1,1,19] = 0;
constraint statestart[1,1,20] = 0;
constraint statestart[1,1,21] = 1;
constraint statestart[1,1,22] = 0;
constraint statestart[1,1,23] = 0;
constraint statestart[1,1,24] = 0;
constraint statestart[1,1,25] = 0;
constraint statestart[1,1,26] = 0;
constraint statestart[1,1,27] = 0;
constraint statestart[1,1,28] = 0;
constraint statestart[1,1,29] = 1;
constraint statestart[1,1,30] = 0;
constraint statestart[1,1,31] = 0;
constraint statestart[1,1,32] = 0;
constraint statestart[1,1,33] = 0;
constraint statestart[1,1,34] = 0;
constraint statestart[1,1,35] = 0;
constraint statestart[1,1,36] = 0;
constraint statestart[1,1,37] = 0;
constraint statestart[1,1,38] = 0;
constraint statestart[1,1,39] = 0;
constraint statestart[1,1,40] = 0;
constraint statestart[1,1,41] = 0;
constraint statestart[1,1,42] = 0;
constraint statestart[1,1,43] = 0;
constraint statestart[1,1,44] = 0;
constraint statestart[1,1,45] = 0;
constraint statestart[1,1,46] = 0;
constraint statestart[1,1,47] = 0;
constraint statestart[1,1,48] = 0;
constraint statestart[1,1,49] = 0;
constraint statestart[1,1,50] = 0;
constraint statestart[1,1,51] = 0;
constraint statestart[1,1,52] = 0;
constraint statestart[1,1,53] = 0;
constraint statestart[1,1,54] = 0;
constraint statestart[1,1,55] = 0;
constraint statestart[1,1,56] = 0;
constraint statestart[1,1,57] = 0;
constraint statestart[1,1,58] = 0;
constraint statestart[1,1,59] = 0;
constraint statestart[1,1,60] = 0;
constraint statestart[1,1,61] = 0;
constraint statestart[1,1,62] = 0;
constraint statestart[1,1,63] = 0;
constraint statestart[1,2,0] = 0;
constraint statestart[1,2,1] = 0;
constraint statestart[1,2,2] = 0;
constraint statestart[1,2,3] = 0;
constraint statestart[1,2,4] = 0;
constraint statestart[1,2,5] = 0;
constraint statestart[1,2,6] = 0;
constraint statestart[1,2,7] = 0;
constraint statestart[1,2,8] = 0;
constraint statestart[1,2,9] = 0;
constraint statestart[1,2,10] = 0;
constraint statestart[1,2,11] = 0;
constraint statestart[1,2,12] = 0;
constraint statestart[1,2,13] = 0;
constraint statestart[1,2,14] = 0;
constraint statestart[1,2,15] = 0;
constraint statestart[1,2,16] = 0;
constraint statestart[1,2,17] = 0;
constraint statestart[1,2,18] = 0;
constraint statestart[1,2,19] = 0;
constraint statestart[1,2,20] = 1;
constraint statestart[1,2,21] = 0;
constraint statestart[1,2,22] = 0;
constraint statestart[1,2,23] = 0;
constraint statestart[1,2,24] = 0;
constraint statestart[1,2,25] = 0;
constraint statestart[1,2,26] = 0;
constraint statestart[1,2,27] = 0;
constraint statestart[1,2,28] = 0;
constraint statestart[1,2,29] = 0;
constraint statestart[1,2,30] = 0;
constraint statestart[1,2,31] = 0;
constraint statestart[1,2,32] = 0;
constraint statestart[1,2,33] = 0;
constraint statestart[1,2,34] = 0;
constraint statestart[1,2,35] = 0;
constraint statestart[1,2,36] = 0;
constraint statestart[1,2,37] = 0;
constraint statestart[1,2,38] = 0;
constraint statestart[1,2,39] = 0;
constraint statestart[1,2,40] = 0;
constraint statestart[1,2,41] = 0;
constraint statestart[1,2,42] = 0;
constraint statestart[1,2,43] = 0;
constraint statestart[1,2,44] = 0;
constraint statestart[1,2,45] = 0;
constraint statestart[1,2,46] = 0;
constraint statestart[1,2,47] = 0;
constraint statestart[1,2,48] = 0;
constraint statestart[1,2,49] = 0;
constraint statestart[1,2,50] = 1;
constraint statestart[1,2,51] = 0;
constraint statestart[1,2,52] = 0;
constraint statestart[1,2,53] = 0;
constraint statestart[1,2,54] = 0;
constraint statestart[1,2,55] = 0;
constraint statestart[1,2,56] = 0;
constraint statestart[1,2,57] = 0;
constraint statestart[1,2,58] = 0;
constraint statestart[1,2,59] = 0;
constraint statestart[1,2,60] = 0;
constraint statestart[1,2,61] = 0;
constraint statestart[1,2,62] = 0;
constraint statestart[1,2,63] = 0;
constraint statestart[1,3,0] = 0;
constraint statestart[1,3,1] = 0;
constraint statestart[1,3,2] = 0;
constraint statestart[1,3,3] = 0;
constraint statestart[1,3,4] = 0;
constraint statestart[1,3,5] = 0;
constraint statestart[1,3,6] = 0;
constraint statestart[1,3,7] = 0;
constraint statestart[1,3,8] = 0;
constraint statestart[1,3,9] = 0;
constraint statestart[1,3,10] = 0;
constraint statestart[1,3,11] = 0;
constraint statestart[1,3,12] = 0;
constraint statestart[1,3,13] = 0;
constraint statestart[1,3,14] = 0;
constraint statestart[1,3,15] = 0;
constraint statestart[1,3,16] = 0;
constraint statestart[1,3,17] = 0;
constraint statestart[1,3,18] = 0;
constraint statestart[1,3,19] = 0;
constraint statestart[1,3,20] = 0;
constraint statestart[1,3,21] = 0;
constraint statestart[1,3,22] = 0;
constraint statestart[1,3,23] = 0;
constraint statestart[1,3,24] = 0;
constraint statestart[1,3,25] = 0;
constraint statestart[1,3,26] = 0;
constraint statestart[1,3,27] = 0;
constraint statestart[1,3,28] = 0;
constraint statestart[1,3,29] = 0;
constraint statestart[1,3,30] = 0;
constraint statestart[1,3,31] = 0;
constraint statestart[1,3,32] = 0;
constraint statestart[1,3,33] = 0;
constraint statestart[1,3,34] = 0;
constraint statestart[1,3,35] = 0;
constraint statestart[1,3,36] = 0;
constraint statestart[1,3,37] = 0;
constraint statestart[1,3,38] = 0;
constraint statestart[1,3,39] = 0;
constraint statestart[1,3,40] = 0;
constraint statestart[1,3,41] = 0;
constraint statestart[1,3,42] = 0;
constraint statestart[1,3,43] = 0;
constraint statestart[1,3,44] = 0;
constraint statestart[1,3,45] = 0;
constraint statestart[1,3,46] = 0;
constraint statestart[1,3,47] = 0;
constraint statestart[1,3,48] = 0;
constraint statestart[1,3,49] = 0;
constraint statestart[1,3,50] = 0;
constraint statestart[1,3,51] = 0;
constraint statestart[1,3,52] = 0;
constraint statestart[1,3,53] = 0;
constraint statestart[1,3,54] = 0;
constraint statestart[1,3,55] = 0;
constraint statestart[1,3,56] = 0;
constraint statestart[1,3,57] = 0;
constraint statestart[1,3,58] = 0;
constraint statestart[1,3,59] = 0;
constraint statestart[1,3,60] = 0;
constraint statestart[1,3,61] = 0;
constraint statestart[1,3,62] = 0;
constraint statestart[1,3,63] = 0;
constraint statestart[1,4,0] = 0;
constraint statestart[1,4,1] = 0;
constraint statestart[1,4,2] = 0;
constraint statestart[1,4,3] = 0;
constraint statestart[1,4,4] = 0;
constraint statestart[1,4,5] = 0;
constraint statestart[1,4,6] = 0;
constraint statestart[1,4,7] = 0;
constraint statestart[1,4,8] = 0;
constraint statestart[1,4,9] = 0;
constraint statestart[1,4,10] = 0;
constraint statestart[1,4,11] = 0;
constraint statestart[1,4,12] = 0;
constraint statestart[1,4,13] = 0;
constraint statestart[1,4,14] = 0;
constraint statestart[1,4,15] = 0;
constraint statestart[1,4,16] = 0;
constraint statestart[1,4,17] = 0;
constraint statestart[1,4,18] = 0;
constraint statestart[1,4,19] = 0;
constraint statestart[1,4,20] = 0;
constraint statestart[1,4,21] = 0;
constraint statestart[1,4,22] = 0;
constraint statestart[1,4,23] = 0;
constraint statestart[1,4,24] = 0;
constraint statestart[1,4,25] = 0;
constraint statestart[1,4,26] = 0;
constraint statestart[1,4,27] = 0;
constraint statestart[1,4,28] = 0;
constraint statestart[1,4,29] = 0;
constraint statestart[1,4,30] = 0;
constraint statestart[1,4,31] = 0;
constraint statestart[1,4,32] = 0;
constraint statestart[1,4,33] = 0;
constraint statestart[1,4,34] = 0;
constraint statestart[1,4,35] = 0;
constraint statestart[1,4,36] = 0;
constraint statestart[1,4,37] = 0;
constraint statestart[1,4,38] = 0;
constraint statestart[1,4,39] = 1;
constraint statestart[1,4,40] = 0;
constraint statestart[1,4,41] = 0;
constraint statestart[1,4,42] = 0;
constraint statestart[1,4,43] = 0;
constraint statestart[1,4,44] = 0;
constraint statestart[1,4,45] = 0;
constraint statestart[1,4,46] = 0;
constraint statestart[1,4,47] = 0;
constraint statestart[1,4,48] = 0;
constraint statestart[1,4,49] = 0;
constraint statestart[1,4,50] = 0;
constraint statestart[1,4,51] = 0;
constraint statestart[1,4,52] = 0;
constraint statestart[1,4,53] = 0;
constraint statestart[1,4,54] = 0;
constraint statestart[1,4,55] = 0;
constraint statestart[1,4,56] = 0;
constraint statestart[1,4,57] = 0;
constraint statestart[1,4,58] = 0;
constraint statestart[1,4,59] = 0;
constraint statestart[1,4,60] = 0;
constraint statestart[1,4,61] = 1;
constraint statestart[1,4,62] = 0;
constraint statestart[1,4,63] = 0;
