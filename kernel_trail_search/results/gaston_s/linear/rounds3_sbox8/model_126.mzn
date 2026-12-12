% ==============================================================================
% Mo hinh quy hoach rang buoc (MiniZinc) tim vet TUYEN TINH cho hoan vi Gaston-S
% Trang thai: 5 hang x 64 cot = 320 bit (mat na tuyen tinh)
% Ham vong:   mo hinh hoa su lan truyen mat na theo anh xa chuyen vi (doi ngau)
%             cua tang tuyen tinh lambda = rho_west o theta (STCPM) o rho_east
% Tham so:    R_e = R_w = (0, 61, 49, 13, 19)
%             R_theta   = (26, 1, 36, 6, 10, 27, 41, 50)
% Ghi chu:    Bang LAT cua S-box chi (5 bit) duoc start.py noi vao cuoi file nay.
% ==============================================================================
include "globals.mzn";
include "chuffed.mzn";

int :nr;              % So vong can danh gia (mac dinh nr = 3)
int :wordsize = 64;   % Do dai moi hang (64 bit)
int :bit = 320;       % Tong kich thuoc trang thai (5 x 64 = 320 bit)
int :R = nr - 1;      % Chi so vong chay tu 0 den R

% Khai bao cac mang mat na tuyen tinh trung gian qua tung tang
array [0..R,0..4, 0..wordsize-1] of var 0..1: statestart; % Truoc tang S-box chi
array [0..R,0..4, 0..wordsize-1] of var 0..1: state_east; % Sau tang dich rho_east (doi ngau)
array [0..R,0..4, 0..wordsize-1] of var 0..1: state_F;    % Thanh phan F_j trong STCPM
array [0..R,0..2, 0..wordsize-1] of var 0..1: state_E;    % E0 (=P), E1 (=Q), Eall (=E)
array [0..R,0..4, 0..wordsize-1] of var 0..1: state_Aj;   % Du phong truoc rho_west
array [0..R,0..4, 0..wordsize-1] of var 0..1: stateend;   % Sau tang S-box chi

% Mang trong so tuyen tinh cua tung S-box (da nhan 100 de dung so nguyen)
array [0..64*(R+1)-1] of var {0,100,200,241,300,400}: prb;
var int: obj;                 % Ham muc tieu: tong trong so tuyen tinh (x100)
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
% 2. Tang dich vong rho_east (chieu doi ngau) voi R_e = (0, 61, 49, 13, 19)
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
    array [0..wordsize-1] of var 0..1:tmp=RRot(array1d(0..wordsize-1,[stateend[r,1,j] | j in 0..wordsize-1]),61),
    array [0..wordsize-1] of var 0..1:tmpb=array1d(0..wordsize-1,[state_east[r,1,j] | j in 0..wordsize-1])
}
in Xor2(tmp,tmpb)
);

constraint forall (r in 0..R-1) (
let {
    array [0..wordsize-1] of var 0..1:tmp=RRot(array1d(0..wordsize-1,[stateend[r,2,j] | j in 0..wordsize-1]),49),
    array [0..wordsize-1] of var 0..1:tmpb=array1d(0..wordsize-1,[state_east[r,2,j] | j in 0..wordsize-1])
}
in Xor2(tmp,tmpb)
);

constraint forall (r in 0..R-1) (
let {
    array [0..wordsize-1] of var 0..1:tmp=RRot(array1d(0..wordsize-1,[stateend[r,3,j] | j in 0..wordsize-1]),13),
    array [0..wordsize-1] of var 0..1:tmpb=array1d(0..wordsize-1,[state_east[r,3,j] | j in 0..wordsize-1])
}
in Xor2(tmp,tmpb)
);

constraint forall (r in 0..R-1) (
let {
    array [0..wordsize-1] of var 0..1:tmp=RRot(array1d(0..wordsize-1,[stateend[r,4,j] | j in 0..wordsize-1]),19),
    array [0..wordsize-1] of var 0..1:tmpb=array1d(0..wordsize-1,[state_east[r,4,j] | j in 0..wordsize-1])
}
in Xor2(tmp,tmpb)
);

% ------------------------------------------------------------------------------
% 3. Tang tron STCPM theta (doi ngau / tu chuyen vi): E0 (=P), E1 (=Q), E, F_j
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

% E1 = Q = sum(Rot(Aj, t_j)) voi (t_0..t_4) = (6, 10, 27, 41, 50)
constraint forall (r in 0..R-1) (
let {
    array [0..wordsize-1] of var 0..1:tmp=RRot(array1d(0..wordsize-1,[state_east[r,0,j] | j in 0..wordsize-1]),6),
    array [0..wordsize-1] of var 0..1:tmpb=RRot(array1d(0..wordsize-1,[state_east[r,1,j] | j in 0..wordsize-1]),10),
    array [0..wordsize-1] of var 0..1:tmpc=RRot(array1d(0..wordsize-1,[state_east[r,2,j] | j in 0..wordsize-1]),27),
    array [0..wordsize-1] of var 0..1:tmpd=RRot(array1d(0..wordsize-1,[state_east[r,3,j] | j in 0..wordsize-1]),41),
    array [0..wordsize-1] of var 0..1:tmpe=RRot(array1d(0..wordsize-1,[state_east[r,4,j] | j in 0..wordsize-1]),50),
    array [0..wordsize-1] of var 0..1:tmpf=array1d(0..wordsize-1,[state_E[r,1,j] | j in 0..wordsize-1])
}
in Xor6(tmp,tmpb,tmpc,tmpd,tmpe,tmpf)
);

% Eall = E = P + Rot(P, c1) voi c1 = 1
constraint forall (r in 0..R-1) (
let {
    array [0..wordsize-1] of var 0..1:tmp=array1d(0..wordsize-1,[state_E[r,0,j] | j in 0..wordsize-1]),
    array [0..wordsize-1] of var 0..1:tmpb=RRot(array1d(0..wordsize-1,[state_E[r,0,j] | j in 0..wordsize-1]),1),
    array [0..wordsize-1] of var 0..1:tmpc=array1d(0..wordsize-1,[state_E[r,2,j] | j in 0..wordsize-1]),
}
in Xor3(tmp,tmpb,tmpc)
);

% F_j = Rot(Q, t_j) + Rot(Q, t_j + c2) voi c2 = 36
% F0 (t_0 = 6, t_0 + 36 = 42)
constraint forall (r in 0..R-1) (
let {
    array [0..wordsize-1] of var 0..1:tmp=RRot(array1d(0..wordsize-1,[state_E[r,1,j] | j in 0..wordsize-1]),6),
    array [0..wordsize-1] of var 0..1:tmpb=RRot(array1d(0..wordsize-1,[state_E[r,1,j] | j in 0..wordsize-1]),42),
    array [0..wordsize-1] of var 0..1:tmpc=array1d(0..wordsize-1,[state_F[r,0,j] | j in 0..wordsize-1]),
}
in Xor3(tmp,tmpb,tmpc)
);

% F1 (t_1 = 10, t_1 + 36 = 46)
constraint forall (r in 0..R-1) (
let {
    array [0..wordsize-1] of var 0..1:tmp=RRot(array1d(0..wordsize-1,[state_E[r,1,j] | j in 0..wordsize-1]),10),
    array [0..wordsize-1] of var 0..1:tmpb=RRot(array1d(0..wordsize-1,[state_E[r,1,j] | j in 0..wordsize-1]),46),
    array [0..wordsize-1] of var 0..1:tmpc=array1d(0..wordsize-1,[state_F[r,1,j] | j in 0..wordsize-1]),
}
in Xor3(tmp,tmpb,tmpc)
);

% F2 (t_2 = 27, t_2 + 36 = 63)
constraint forall (r in 0..R-1) (
let {
    array [0..wordsize-1] of var 0..1:tmp=RRot(array1d(0..wordsize-1,[state_E[r,1,j] | j in 0..wordsize-1]),27),
    array [0..wordsize-1] of var 0..1:tmpb=RRot(array1d(0..wordsize-1,[state_E[r,1,j] | j in 0..wordsize-1]),63),
    array [0..wordsize-1] of var 0..1:tmpc=array1d(0..wordsize-1,[state_F[r,2,j] | j in 0..wordsize-1]),
}
in Xor3(tmp,tmpb,tmpc)
);

% F3 (t_3 = 41, (t_3 + 36) mod 64 = 13)
constraint forall (r in 0..R-1) (
let {
    array [0..wordsize-1] of var 0..1:tmp=RRot(array1d(0..wordsize-1,[state_E[r,1,j] | j in 0..wordsize-1]),41),
    array [0..wordsize-1] of var 0..1:tmpb=RRot(array1d(0..wordsize-1,[state_E[r,1,j] | j in 0..wordsize-1]),13),
    array [0..wordsize-1] of var 0..1:tmpc=array1d(0..wordsize-1,[state_F[r,3,j] | j in 0..wordsize-1]),
}
in Xor3(tmp,tmpb,tmpc)
);

% F4 (t_4 = 50, (t_4 + 36) mod 64 = 22)
constraint forall (r in 0..R-1) (
let {
    array [0..wordsize-1] of var 0..1:tmp=RRot(array1d(0..wordsize-1,[state_E[r,1,j] | j in 0..wordsize-1]),50),
    array [0..wordsize-1] of var 0..1:tmpb=RRot(array1d(0..wordsize-1,[state_E[r,1,j] | j in 0..wordsize-1]),22),
    array [0..wordsize-1] of var 0..1:tmpc=array1d(0..wordsize-1,[state_F[r,4,j] | j in 0..wordsize-1]),
}
in Xor3(tmp,tmpb,tmpc)
);

% ------------------------------------------------------------------------------
% 4. Cap nhat cac hang A_j (c0 = 26) ket hop tang dich rho_west -> vong r+1
% ------------------------------------------------------------------------------
% Hang 0 (dich nguoc 0)
constraint forall (r in 0..R-1) (
let {
    array [0..wordsize-1] of var 0..1:tmp=array1d(0..wordsize-1,[state_east[r,0,j] | j in 0..wordsize-1]),
    array [0..wordsize-1] of var 0..1:tmpb=RRot(array1d(0..wordsize-1,[state_E[r,2,j] | j in 0..wordsize-1]),26),
    array [0..wordsize-1] of var 0..1:tmpc=RRot(array1d(0..wordsize-1,[state_F[r,0,j] | j in 0..wordsize-1]),26),
    array [0..wordsize-1] of var 0..1:tmpd=array1d(0..wordsize-1,[statestart[r+1,0,j] | j in 0..wordsize-1])
}
in Xor4(tmp,tmpb,tmpc,tmpd)
);

% Hang 1 (64 - 61 = 3)
constraint forall (r in 0..R-1) (
let {
    array [0..wordsize-1] of var 0..1:tmp=array1d(0..wordsize-1,[state_east[r,1,j] | j in 0..wordsize-1]),
    array [0..wordsize-1] of var 0..1:tmpb=RRot(array1d(0..wordsize-1,[state_E[r,2,j] | j in 0..wordsize-1]),26),
    array [0..wordsize-1] of var 0..1:tmpc=RRot(array1d(0..wordsize-1,[state_F[r,1,j] | j in 0..wordsize-1]),26),
    array [0..wordsize-1] of var 0..1:tmpd=RRot(array1d(0..wordsize-1,[statestart[r+1,1,j] | j in 0..wordsize-1]),3)
}
in Xor4(tmp,tmpb,tmpc,tmpd)
);

% Hang 2 (64 - 49 = 15)
constraint forall (r in 0..R-1) (
let {
    array [0..wordsize-1] of var 0..1:tmp=array1d(0..wordsize-1,[state_east[r,2,j] | j in 0..wordsize-1]),
    array [0..wordsize-1] of var 0..1:tmpb=RRot(array1d(0..wordsize-1,[state_E[r,2,j] | j in 0..wordsize-1]),26),
    array [0..wordsize-1] of var 0..1:tmpc=RRot(array1d(0..wordsize-1,[state_F[r,2,j] | j in 0..wordsize-1]),26),
    array [0..wordsize-1] of var 0..1:tmpd=RRot(array1d(0..wordsize-1,[statestart[r+1,2,j] | j in 0..wordsize-1]),15)
}
in Xor4(tmp,tmpb,tmpc,tmpd)
);

% Hang 3 (64 - 13 = 51)
constraint forall (r in 0..R-1) (
let {
    array [0..wordsize-1] of var 0..1:tmp=array1d(0..wordsize-1,[state_east[r,3,j] | j in 0..wordsize-1]),
    array [0..wordsize-1] of var 0..1:tmpb=RRot(array1d(0..wordsize-1,[state_E[r,2,j] | j in 0..wordsize-1]),26),
    array [0..wordsize-1] of var 0..1:tmpc=RRot(array1d(0..wordsize-1,[state_F[r,3,j] | j in 0..wordsize-1]),26),
    array [0..wordsize-1] of var 0..1:tmpd=RRot(array1d(0..wordsize-1,[statestart[r+1,3,j] | j in 0..wordsize-1]),51)
}
in Xor4(tmp,tmpb,tmpc,tmpd)
);

% Hang 4 (64 - 19 = 45)
constraint forall (r in 0..R-1) (
let {
    array [0..wordsize-1] of var 0..1:tmp=array1d(0..wordsize-1,[state_east[r,4,j] | j in 0..wordsize-1]),
    array [0..wordsize-1] of var 0..1:tmpb=RRot(array1d(0..wordsize-1,[state_E[r,2,j] | j in 0..wordsize-1]),26),
    array [0..wordsize-1] of var 0..1:tmpc=RRot(array1d(0..wordsize-1,[state_F[r,4,j] | j in 0..wordsize-1]),26),
    array [0..wordsize-1] of var 0..1:tmpd=RRot(array1d(0..wordsize-1,[statestart[r+1,4,j] | j in 0..wordsize-1]),45)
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
% 6. Cac ham va vi tu ho tro (dich vong chieu doi ngau cho mo hinh tuyen tinh)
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

predicate checkzero(array[int] of var 0..1: a) =
    let { int: len = length(a) }
    in sum(i in 1..len) (a[i]) = 0;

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
constraint stateend[0,0,63-0] = 1;
constraint stateend[0,0,63-1] = 0;
constraint stateend[0,0,63-2] = 0;
constraint stateend[0,0,63-3] = 0;
constraint stateend[0,0,63-4] = 0;
constraint stateend[0,0,63-5] = 0;
constraint stateend[0,0,63-6] = 0;
constraint stateend[0,0,63-7] = 0;
constraint stateend[0,0,63-8] = 0;
constraint stateend[0,0,63-9] = 0;
constraint stateend[0,0,63-10] = 0;
constraint stateend[0,0,63-11] = 0;
constraint stateend[0,0,63-12] = 0;
constraint stateend[0,0,63-13] = 0;
constraint stateend[0,0,63-14] = 0;
constraint stateend[0,0,63-15] = 0;
constraint stateend[0,0,63-16] = 0;
constraint stateend[0,0,63-17] = 0;
constraint stateend[0,0,63-18] = 0;
constraint stateend[0,0,63-19] = 0;
constraint stateend[0,0,63-20] = 0;
constraint stateend[0,0,63-21] = 0;
constraint stateend[0,0,63-22] = 0;
constraint stateend[0,0,63-23] = 0;
constraint stateend[0,0,63-24] = 0;
constraint stateend[0,0,63-25] = 0;
constraint stateend[0,0,63-26] = 0;
constraint stateend[0,0,63-27] = 0;
constraint stateend[0,0,63-28] = 0;
constraint stateend[0,0,63-29] = 0;
constraint stateend[0,0,63-30] = 0;
constraint stateend[0,0,63-31] = 0;
constraint stateend[0,0,63-32] = 0;
constraint stateend[0,0,63-33] = 0;
constraint stateend[0,0,63-34] = 0;
constraint stateend[0,0,63-35] = 0;
constraint stateend[0,0,63-36] = 0;
constraint stateend[0,0,63-37] = 0;
constraint stateend[0,0,63-38] = 0;
constraint stateend[0,0,63-39] = 0;
constraint stateend[0,0,63-40] = 0;
constraint stateend[0,0,63-41] = 0;
constraint stateend[0,0,63-42] = 0;
constraint stateend[0,0,63-43] = 0;
constraint stateend[0,0,63-44] = 0;
constraint stateend[0,0,63-45] = 0;
constraint stateend[0,0,63-46] = 0;
constraint stateend[0,0,63-47] = 0;
constraint stateend[0,0,63-48] = 0;
constraint stateend[0,0,63-49] = 0;
constraint stateend[0,0,63-50] = 0;
constraint stateend[0,0,63-51] = 0;
constraint stateend[0,0,63-52] = 0;
constraint stateend[0,0,63-53] = 0;
constraint stateend[0,0,63-54] = 0;
constraint stateend[0,0,63-55] = 0;
constraint stateend[0,0,63-56] = 0;
constraint stateend[0,0,63-57] = 0;
constraint stateend[0,0,63-58] = 0;
constraint stateend[0,0,63-59] = 0;
constraint stateend[0,0,63-60] = 0;
constraint stateend[0,0,63-61] = 0;
constraint stateend[0,0,63-62] = 0;
constraint stateend[0,0,63-63] = 0;
constraint stateend[0,1,63-0] = 0;
constraint stateend[0,1,63-1] = 0;
constraint stateend[0,1,63-2] = 0;
constraint stateend[0,1,63-3] = 0;
constraint stateend[0,1,63-4] = 0;
constraint stateend[0,1,63-5] = 0;
constraint stateend[0,1,63-6] = 0;
constraint stateend[0,1,63-7] = 0;
constraint stateend[0,1,63-8] = 0;
constraint stateend[0,1,63-9] = 0;
constraint stateend[0,1,63-10] = 0;
constraint stateend[0,1,63-11] = 0;
constraint stateend[0,1,63-12] = 0;
constraint stateend[0,1,63-13] = 0;
constraint stateend[0,1,63-14] = 0;
constraint stateend[0,1,63-15] = 0;
constraint stateend[0,1,63-16] = 0;
constraint stateend[0,1,63-17] = 0;
constraint stateend[0,1,63-18] = 0;
constraint stateend[0,1,63-19] = 0;
constraint stateend[0,1,63-20] = 0;
constraint stateend[0,1,63-21] = 0;
constraint stateend[0,1,63-22] = 0;
constraint stateend[0,1,63-23] = 0;
constraint stateend[0,1,63-24] = 0;
constraint stateend[0,1,63-25] = 0;
constraint stateend[0,1,63-26] = 0;
constraint stateend[0,1,63-27] = 0;
constraint stateend[0,1,63-28] = 0;
constraint stateend[0,1,63-29] = 0;
constraint stateend[0,1,63-30] = 0;
constraint stateend[0,1,63-31] = 0;
constraint stateend[0,1,63-32] = 0;
constraint stateend[0,1,63-33] = 0;
constraint stateend[0,1,63-34] = 0;
constraint stateend[0,1,63-35] = 0;
constraint stateend[0,1,63-36] = 0;
constraint stateend[0,1,63-37] = 0;
constraint stateend[0,1,63-38] = 0;
constraint stateend[0,1,63-39] = 0;
constraint stateend[0,1,63-40] = 0;
constraint stateend[0,1,63-41] = 0;
constraint stateend[0,1,63-42] = 0;
constraint stateend[0,1,63-43] = 0;
constraint stateend[0,1,63-44] = 0;
constraint stateend[0,1,63-45] = 0;
constraint stateend[0,1,63-46] = 0;
constraint stateend[0,1,63-47] = 1;
constraint stateend[0,1,63-48] = 0;
constraint stateend[0,1,63-49] = 0;
constraint stateend[0,1,63-50] = 0;
constraint stateend[0,1,63-51] = 0;
constraint stateend[0,1,63-52] = 0;
constraint stateend[0,1,63-53] = 0;
constraint stateend[0,1,63-54] = 0;
constraint stateend[0,1,63-55] = 0;
constraint stateend[0,1,63-56] = 0;
constraint stateend[0,1,63-57] = 0;
constraint stateend[0,1,63-58] = 0;
constraint stateend[0,1,63-59] = 0;
constraint stateend[0,1,63-60] = 0;
constraint stateend[0,1,63-61] = 0;
constraint stateend[0,1,63-62] = 0;
constraint stateend[0,1,63-63] = 0;
constraint stateend[0,2,63-0] = 0;
constraint stateend[0,2,63-1] = 0;
constraint stateend[0,2,63-2] = 0;
constraint stateend[0,2,63-3] = 0;
constraint stateend[0,2,63-4] = 0;
constraint stateend[0,2,63-5] = 0;
constraint stateend[0,2,63-6] = 0;
constraint stateend[0,2,63-7] = 0;
constraint stateend[0,2,63-8] = 0;
constraint stateend[0,2,63-9] = 0;
constraint stateend[0,2,63-10] = 0;
constraint stateend[0,2,63-11] = 0;
constraint stateend[0,2,63-12] = 0;
constraint stateend[0,2,63-13] = 0;
constraint stateend[0,2,63-14] = 0;
constraint stateend[0,2,63-15] = 0;
constraint stateend[0,2,63-16] = 0;
constraint stateend[0,2,63-17] = 0;
constraint stateend[0,2,63-18] = 0;
constraint stateend[0,2,63-19] = 0;
constraint stateend[0,2,63-20] = 0;
constraint stateend[0,2,63-21] = 0;
constraint stateend[0,2,63-22] = 0;
constraint stateend[0,2,63-23] = 0;
constraint stateend[0,2,63-24] = 0;
constraint stateend[0,2,63-25] = 0;
constraint stateend[0,2,63-26] = 0;
constraint stateend[0,2,63-27] = 0;
constraint stateend[0,2,63-28] = 0;
constraint stateend[0,2,63-29] = 0;
constraint stateend[0,2,63-30] = 0;
constraint stateend[0,2,63-31] = 0;
constraint stateend[0,2,63-32] = 0;
constraint stateend[0,2,63-33] = 0;
constraint stateend[0,2,63-34] = 0;
constraint stateend[0,2,63-35] = 1;
constraint stateend[0,2,63-36] = 0;
constraint stateend[0,2,63-37] = 0;
constraint stateend[0,2,63-38] = 0;
constraint stateend[0,2,63-39] = 0;
constraint stateend[0,2,63-40] = 0;
constraint stateend[0,2,63-41] = 0;
constraint stateend[0,2,63-42] = 0;
constraint stateend[0,2,63-43] = 0;
constraint stateend[0,2,63-44] = 0;
constraint stateend[0,2,63-45] = 0;
constraint stateend[0,2,63-46] = 0;
constraint stateend[0,2,63-47] = 0;
constraint stateend[0,2,63-48] = 0;
constraint stateend[0,2,63-49] = 0;
constraint stateend[0,2,63-50] = 0;
constraint stateend[0,2,63-51] = 0;
constraint stateend[0,2,63-52] = 0;
constraint stateend[0,2,63-53] = 0;
constraint stateend[0,2,63-54] = 0;
constraint stateend[0,2,63-55] = 0;
constraint stateend[0,2,63-56] = 0;
constraint stateend[0,2,63-57] = 0;
constraint stateend[0,2,63-58] = 0;
constraint stateend[0,2,63-59] = 0;
constraint stateend[0,2,63-60] = 0;
constraint stateend[0,2,63-61] = 0;
constraint stateend[0,2,63-62] = 0;
constraint stateend[0,2,63-63] = 0;
constraint stateend[0,3,63-0] = 0;
constraint stateend[0,3,63-1] = 0;
constraint stateend[0,3,63-2] = 0;
constraint stateend[0,3,63-3] = 0;
constraint stateend[0,3,63-4] = 0;
constraint stateend[0,3,63-5] = 0;
constraint stateend[0,3,63-6] = 0;
constraint stateend[0,3,63-7] = 0;
constraint stateend[0,3,63-8] = 0;
constraint stateend[0,3,63-9] = 0;
constraint stateend[0,3,63-10] = 0;
constraint stateend[0,3,63-11] = 0;
constraint stateend[0,3,63-12] = 0;
constraint stateend[0,3,63-13] = 1;
constraint stateend[0,3,63-14] = 0;
constraint stateend[0,3,63-15] = 0;
constraint stateend[0,3,63-16] = 0;
constraint stateend[0,3,63-17] = 0;
constraint stateend[0,3,63-18] = 0;
constraint stateend[0,3,63-19] = 0;
constraint stateend[0,3,63-20] = 0;
constraint stateend[0,3,63-21] = 0;
constraint stateend[0,3,63-22] = 0;
constraint stateend[0,3,63-23] = 0;
constraint stateend[0,3,63-24] = 0;
constraint stateend[0,3,63-25] = 0;
constraint stateend[0,3,63-26] = 0;
constraint stateend[0,3,63-27] = 0;
constraint stateend[0,3,63-28] = 0;
constraint stateend[0,3,63-29] = 0;
constraint stateend[0,3,63-30] = 0;
constraint stateend[0,3,63-31] = 0;
constraint stateend[0,3,63-32] = 0;
constraint stateend[0,3,63-33] = 0;
constraint stateend[0,3,63-34] = 0;
constraint stateend[0,3,63-35] = 0;
constraint stateend[0,3,63-36] = 0;
constraint stateend[0,3,63-37] = 0;
constraint stateend[0,3,63-38] = 0;
constraint stateend[0,3,63-39] = 1;
constraint stateend[0,3,63-40] = 0;
constraint stateend[0,3,63-41] = 0;
constraint stateend[0,3,63-42] = 0;
constraint stateend[0,3,63-43] = 0;
constraint stateend[0,3,63-44] = 0;
constraint stateend[0,3,63-45] = 0;
constraint stateend[0,3,63-46] = 0;
constraint stateend[0,3,63-47] = 0;
constraint stateend[0,3,63-48] = 1;
constraint stateend[0,3,63-49] = 0;
constraint stateend[0,3,63-50] = 0;
constraint stateend[0,3,63-51] = 0;
constraint stateend[0,3,63-52] = 0;
constraint stateend[0,3,63-53] = 0;
constraint stateend[0,3,63-54] = 0;
constraint stateend[0,3,63-55] = 0;
constraint stateend[0,3,63-56] = 0;
constraint stateend[0,3,63-57] = 0;
constraint stateend[0,3,63-58] = 0;
constraint stateend[0,3,63-59] = 0;
constraint stateend[0,3,63-60] = 0;
constraint stateend[0,3,63-61] = 0;
constraint stateend[0,3,63-62] = 0;
constraint stateend[0,3,63-63] = 0;
constraint stateend[0,4,63-0] = 0;
constraint stateend[0,4,63-1] = 0;
constraint stateend[0,4,63-2] = 0;
constraint stateend[0,4,63-3] = 0;
constraint stateend[0,4,63-4] = 0;
constraint stateend[0,4,63-5] = 0;
constraint stateend[0,4,63-6] = 0;
constraint stateend[0,4,63-7] = 0;
constraint stateend[0,4,63-8] = 0;
constraint stateend[0,4,63-9] = 0;
constraint stateend[0,4,63-10] = 0;
constraint stateend[0,4,63-11] = 0;
constraint stateend[0,4,63-12] = 0;
constraint stateend[0,4,63-13] = 0;
constraint stateend[0,4,63-14] = 0;
constraint stateend[0,4,63-15] = 0;
constraint stateend[0,4,63-16] = 0;
constraint stateend[0,4,63-17] = 0;
constraint stateend[0,4,63-18] = 0;
constraint stateend[0,4,63-19] = 0;
constraint stateend[0,4,63-20] = 0;
constraint stateend[0,4,63-21] = 0;
constraint stateend[0,4,63-22] = 0;
constraint stateend[0,4,63-23] = 0;
constraint stateend[0,4,63-24] = 0;
constraint stateend[0,4,63-25] = 0;
constraint stateend[0,4,63-26] = 0;
constraint stateend[0,4,63-27] = 0;
constraint stateend[0,4,63-28] = 0;
constraint stateend[0,4,63-29] = 0;
constraint stateend[0,4,63-30] = 0;
constraint stateend[0,4,63-31] = 0;
constraint stateend[0,4,63-32] = 0;
constraint stateend[0,4,63-33] = 0;
constraint stateend[0,4,63-34] = 0;
constraint stateend[0,4,63-35] = 0;
constraint stateend[0,4,63-36] = 0;
constraint stateend[0,4,63-37] = 0;
constraint stateend[0,4,63-38] = 0;
constraint stateend[0,4,63-39] = 0;
constraint stateend[0,4,63-40] = 0;
constraint stateend[0,4,63-41] = 0;
constraint stateend[0,4,63-42] = 0;
constraint stateend[0,4,63-43] = 0;
constraint stateend[0,4,63-44] = 0;
constraint stateend[0,4,63-45] = 1;
constraint stateend[0,4,63-46] = 0;
constraint stateend[0,4,63-47] = 0;
constraint stateend[0,4,63-48] = 0;
constraint stateend[0,4,63-49] = 0;
constraint stateend[0,4,63-50] = 0;
constraint stateend[0,4,63-51] = 0;
constraint stateend[0,4,63-52] = 0;
constraint stateend[0,4,63-53] = 0;
constraint stateend[0,4,63-54] = 1;
constraint stateend[0,4,63-55] = 0;
constraint stateend[0,4,63-56] = 0;
constraint stateend[0,4,63-57] = 0;
constraint stateend[0,4,63-58] = 0;
constraint stateend[0,4,63-59] = 0;
constraint stateend[0,4,63-60] = 0;
constraint stateend[0,4,63-61] = 0;
constraint stateend[0,4,63-62] = 0;
constraint stateend[0,4,63-63] = 0;
constraint statestart[1,0,63-0] = 1;
constraint statestart[1,0,63-1] = 0;
constraint statestart[1,0,63-2] = 0;
constraint statestart[1,0,63-3] = 0;
constraint statestart[1,0,63-4] = 0;
constraint statestart[1,0,63-5] = 0;
constraint statestart[1,0,63-6] = 0;
constraint statestart[1,0,63-7] = 0;
constraint statestart[1,0,63-8] = 0;
constraint statestart[1,0,63-9] = 0;
constraint statestart[1,0,63-10] = 0;
constraint statestart[1,0,63-11] = 0;
constraint statestart[1,0,63-12] = 0;
constraint statestart[1,0,63-13] = 0;
constraint statestart[1,0,63-14] = 0;
constraint statestart[1,0,63-15] = 0;
constraint statestart[1,0,63-16] = 0;
constraint statestart[1,0,63-17] = 0;
constraint statestart[1,0,63-18] = 0;
constraint statestart[1,0,63-19] = 0;
constraint statestart[1,0,63-20] = 0;
constraint statestart[1,0,63-21] = 0;
constraint statestart[1,0,63-22] = 0;
constraint statestart[1,0,63-23] = 0;
constraint statestart[1,0,63-24] = 0;
constraint statestart[1,0,63-25] = 0;
constraint statestart[1,0,63-26] = 0;
constraint statestart[1,0,63-27] = 0;
constraint statestart[1,0,63-28] = 0;
constraint statestart[1,0,63-29] = 0;
constraint statestart[1,0,63-30] = 0;
constraint statestart[1,0,63-31] = 0;
constraint statestart[1,0,63-32] = 0;
constraint statestart[1,0,63-33] = 0;
constraint statestart[1,0,63-34] = 0;
constraint statestart[1,0,63-35] = 0;
constraint statestart[1,0,63-36] = 0;
constraint statestart[1,0,63-37] = 0;
constraint statestart[1,0,63-38] = 0;
constraint statestart[1,0,63-39] = 0;
constraint statestart[1,0,63-40] = 0;
constraint statestart[1,0,63-41] = 0;
constraint statestart[1,0,63-42] = 0;
constraint statestart[1,0,63-43] = 0;
constraint statestart[1,0,63-44] = 0;
constraint statestart[1,0,63-45] = 0;
constraint statestart[1,0,63-46] = 0;
constraint statestart[1,0,63-47] = 0;
constraint statestart[1,0,63-48] = 0;
constraint statestart[1,0,63-49] = 0;
constraint statestart[1,0,63-50] = 0;
constraint statestart[1,0,63-51] = 0;
constraint statestart[1,0,63-52] = 0;
constraint statestart[1,0,63-53] = 0;
constraint statestart[1,0,63-54] = 0;
constraint statestart[1,0,63-55] = 0;
constraint statestart[1,0,63-56] = 0;
constraint statestart[1,0,63-57] = 0;
constraint statestart[1,0,63-58] = 0;
constraint statestart[1,0,63-59] = 0;
constraint statestart[1,0,63-60] = 0;
constraint statestart[1,0,63-61] = 0;
constraint statestart[1,0,63-62] = 0;
constraint statestart[1,0,63-63] = 0;
constraint statestart[1,1,63-0] = 0;
constraint statestart[1,1,63-1] = 0;
constraint statestart[1,1,63-2] = 0;
constraint statestart[1,1,63-3] = 0;
constraint statestart[1,1,63-4] = 0;
constraint statestart[1,1,63-5] = 0;
constraint statestart[1,1,63-6] = 0;
constraint statestart[1,1,63-7] = 0;
constraint statestart[1,1,63-8] = 0;
constraint statestart[1,1,63-9] = 0;
constraint statestart[1,1,63-10] = 0;
constraint statestart[1,1,63-11] = 0;
constraint statestart[1,1,63-12] = 0;
constraint statestart[1,1,63-13] = 0;
constraint statestart[1,1,63-14] = 0;
constraint statestart[1,1,63-15] = 0;
constraint statestart[1,1,63-16] = 0;
constraint statestart[1,1,63-17] = 0;
constraint statestart[1,1,63-18] = 0;
constraint statestart[1,1,63-19] = 0;
constraint statestart[1,1,63-20] = 0;
constraint statestart[1,1,63-21] = 0;
constraint statestart[1,1,63-22] = 0;
constraint statestart[1,1,63-23] = 0;
constraint statestart[1,1,63-24] = 0;
constraint statestart[1,1,63-25] = 0;
constraint statestart[1,1,63-26] = 0;
constraint statestart[1,1,63-27] = 0;
constraint statestart[1,1,63-28] = 0;
constraint statestart[1,1,63-29] = 0;
constraint statestart[1,1,63-30] = 0;
constraint statestart[1,1,63-31] = 0;
constraint statestart[1,1,63-32] = 0;
constraint statestart[1,1,63-33] = 0;
constraint statestart[1,1,63-34] = 0;
constraint statestart[1,1,63-35] = 0;
constraint statestart[1,1,63-36] = 0;
constraint statestart[1,1,63-37] = 0;
constraint statestart[1,1,63-38] = 0;
constraint statestart[1,1,63-39] = 0;
constraint statestart[1,1,63-40] = 0;
constraint statestart[1,1,63-41] = 0;
constraint statestart[1,1,63-42] = 0;
constraint statestart[1,1,63-43] = 0;
constraint statestart[1,1,63-44] = 0;
constraint statestart[1,1,63-45] = 0;
constraint statestart[1,1,63-46] = 0;
constraint statestart[1,1,63-47] = 0;
constraint statestart[1,1,63-48] = 0;
constraint statestart[1,1,63-49] = 0;
constraint statestart[1,1,63-50] = 0;
constraint statestart[1,1,63-51] = 0;
constraint statestart[1,1,63-52] = 0;
constraint statestart[1,1,63-53] = 1;
constraint statestart[1,1,63-54] = 0;
constraint statestart[1,1,63-55] = 0;
constraint statestart[1,1,63-56] = 0;
constraint statestart[1,1,63-57] = 0;
constraint statestart[1,1,63-58] = 0;
constraint statestart[1,1,63-59] = 0;
constraint statestart[1,1,63-60] = 0;
constraint statestart[1,1,63-61] = 0;
constraint statestart[1,1,63-62] = 0;
constraint statestart[1,1,63-63] = 0;
constraint statestart[1,2,63-0] = 0;
constraint statestart[1,2,63-1] = 1;
constraint statestart[1,2,63-2] = 0;
constraint statestart[1,2,63-3] = 0;
constraint statestart[1,2,63-4] = 0;
constraint statestart[1,2,63-5] = 0;
constraint statestart[1,2,63-6] = 0;
constraint statestart[1,2,63-7] = 0;
constraint statestart[1,2,63-8] = 0;
constraint statestart[1,2,63-9] = 0;
constraint statestart[1,2,63-10] = 0;
constraint statestart[1,2,63-11] = 0;
constraint statestart[1,2,63-12] = 0;
constraint statestart[1,2,63-13] = 0;
constraint statestart[1,2,63-14] = 0;
constraint statestart[1,2,63-15] = 0;
constraint statestart[1,2,63-16] = 0;
constraint statestart[1,2,63-17] = 0;
constraint statestart[1,2,63-18] = 0;
constraint statestart[1,2,63-19] = 0;
constraint statestart[1,2,63-20] = 0;
constraint statestart[1,2,63-21] = 0;
constraint statestart[1,2,63-22] = 0;
constraint statestart[1,2,63-23] = 0;
constraint statestart[1,2,63-24] = 0;
constraint statestart[1,2,63-25] = 0;
constraint statestart[1,2,63-26] = 0;
constraint statestart[1,2,63-27] = 0;
constraint statestart[1,2,63-28] = 0;
constraint statestart[1,2,63-29] = 0;
constraint statestart[1,2,63-30] = 0;
constraint statestart[1,2,63-31] = 0;
constraint statestart[1,2,63-32] = 0;
constraint statestart[1,2,63-33] = 0;
constraint statestart[1,2,63-34] = 0;
constraint statestart[1,2,63-35] = 0;
constraint statestart[1,2,63-36] = 0;
constraint statestart[1,2,63-37] = 0;
constraint statestart[1,2,63-38] = 0;
constraint statestart[1,2,63-39] = 0;
constraint statestart[1,2,63-40] = 0;
constraint statestart[1,2,63-41] = 0;
constraint statestart[1,2,63-42] = 0;
constraint statestart[1,2,63-43] = 0;
constraint statestart[1,2,63-44] = 0;
constraint statestart[1,2,63-45] = 0;
constraint statestart[1,2,63-46] = 0;
constraint statestart[1,2,63-47] = 0;
constraint statestart[1,2,63-48] = 0;
constraint statestart[1,2,63-49] = 0;
constraint statestart[1,2,63-50] = 0;
constraint statestart[1,2,63-51] = 0;
constraint statestart[1,2,63-52] = 0;
constraint statestart[1,2,63-53] = 0;
constraint statestart[1,2,63-54] = 0;
constraint statestart[1,2,63-55] = 0;
constraint statestart[1,2,63-56] = 0;
constraint statestart[1,2,63-57] = 0;
constraint statestart[1,2,63-58] = 0;
constraint statestart[1,2,63-59] = 0;
constraint statestart[1,2,63-60] = 0;
constraint statestart[1,2,63-61] = 0;
constraint statestart[1,2,63-62] = 0;
constraint statestart[1,2,63-63] = 0;
constraint statestart[1,3,63-0] = 0;
constraint statestart[1,3,63-1] = 0;
constraint statestart[1,3,63-2] = 0;
constraint statestart[1,3,63-3] = 0;
constraint statestart[1,3,63-4] = 0;
constraint statestart[1,3,63-5] = 0;
constraint statestart[1,3,63-6] = 0;
constraint statestart[1,3,63-7] = 0;
constraint statestart[1,3,63-8] = 0;
constraint statestart[1,3,63-9] = 0;
constraint statestart[1,3,63-10] = 0;
constraint statestart[1,3,63-11] = 0;
constraint statestart[1,3,63-12] = 0;
constraint statestart[1,3,63-13] = 1;
constraint statestart[1,3,63-14] = 0;
constraint statestart[1,3,63-15] = 0;
constraint statestart[1,3,63-16] = 0;
constraint statestart[1,3,63-17] = 0;
constraint statestart[1,3,63-18] = 0;
constraint statestart[1,3,63-19] = 0;
constraint statestart[1,3,63-20] = 0;
constraint statestart[1,3,63-21] = 0;
constraint statestart[1,3,63-22] = 1;
constraint statestart[1,3,63-23] = 0;
constraint statestart[1,3,63-24] = 0;
constraint statestart[1,3,63-25] = 0;
constraint statestart[1,3,63-26] = 0;
constraint statestart[1,3,63-27] = 0;
constraint statestart[1,3,63-28] = 0;
constraint statestart[1,3,63-29] = 0;
constraint statestart[1,3,63-30] = 0;
constraint statestart[1,3,63-31] = 0;
constraint statestart[1,3,63-32] = 0;
constraint statestart[1,3,63-33] = 0;
constraint statestart[1,3,63-34] = 0;
constraint statestart[1,3,63-35] = 0;
constraint statestart[1,3,63-36] = 0;
constraint statestart[1,3,63-37] = 0;
constraint statestart[1,3,63-38] = 0;
constraint statestart[1,3,63-39] = 0;
constraint statestart[1,3,63-40] = 0;
constraint statestart[1,3,63-41] = 0;
constraint statestart[1,3,63-42] = 0;
constraint statestart[1,3,63-43] = 0;
constraint statestart[1,3,63-44] = 0;
constraint statestart[1,3,63-45] = 0;
constraint statestart[1,3,63-46] = 0;
constraint statestart[1,3,63-47] = 0;
constraint statestart[1,3,63-48] = 0;
constraint statestart[1,3,63-49] = 0;
constraint statestart[1,3,63-50] = 0;
constraint statestart[1,3,63-51] = 1;
constraint statestart[1,3,63-52] = 0;
constraint statestart[1,3,63-53] = 0;
constraint statestart[1,3,63-54] = 0;
constraint statestart[1,3,63-55] = 0;
constraint statestart[1,3,63-56] = 0;
constraint statestart[1,3,63-57] = 0;
constraint statestart[1,3,63-58] = 0;
constraint statestart[1,3,63-59] = 0;
constraint statestart[1,3,63-60] = 0;
constraint statestart[1,3,63-61] = 0;
constraint statestart[1,3,63-62] = 0;
constraint statestart[1,3,63-63] = 0;
constraint statestart[1,4,63-0] = 0;
constraint statestart[1,4,63-1] = 0;
constraint statestart[1,4,63-2] = 0;
constraint statestart[1,4,63-3] = 0;
constraint statestart[1,4,63-4] = 0;
constraint statestart[1,4,63-5] = 0;
constraint statestart[1,4,63-6] = 0;
constraint statestart[1,4,63-7] = 1;
constraint statestart[1,4,63-8] = 0;
constraint statestart[1,4,63-9] = 0;
constraint statestart[1,4,63-10] = 0;
constraint statestart[1,4,63-11] = 0;
constraint statestart[1,4,63-12] = 0;
constraint statestart[1,4,63-13] = 0;
constraint statestart[1,4,63-14] = 0;
constraint statestart[1,4,63-15] = 0;
constraint statestart[1,4,63-16] = 1;
constraint statestart[1,4,63-17] = 0;
constraint statestart[1,4,63-18] = 0;
constraint statestart[1,4,63-19] = 0;
constraint statestart[1,4,63-20] = 0;
constraint statestart[1,4,63-21] = 0;
constraint statestart[1,4,63-22] = 0;
constraint statestart[1,4,63-23] = 0;
constraint statestart[1,4,63-24] = 0;
constraint statestart[1,4,63-25] = 0;
constraint statestart[1,4,63-26] = 0;
constraint statestart[1,4,63-27] = 0;
constraint statestart[1,4,63-28] = 0;
constraint statestart[1,4,63-29] = 0;
constraint statestart[1,4,63-30] = 0;
constraint statestart[1,4,63-31] = 0;
constraint statestart[1,4,63-32] = 0;
constraint statestart[1,4,63-33] = 0;
constraint statestart[1,4,63-34] = 0;
constraint statestart[1,4,63-35] = 0;
constraint statestart[1,4,63-36] = 0;
constraint statestart[1,4,63-37] = 0;
constraint statestart[1,4,63-38] = 0;
constraint statestart[1,4,63-39] = 0;
constraint statestart[1,4,63-40] = 0;
constraint statestart[1,4,63-41] = 0;
constraint statestart[1,4,63-42] = 0;
constraint statestart[1,4,63-43] = 0;
constraint statestart[1,4,63-44] = 0;
constraint statestart[1,4,63-45] = 0;
constraint statestart[1,4,63-46] = 0;
constraint statestart[1,4,63-47] = 0;
constraint statestart[1,4,63-48] = 0;
constraint statestart[1,4,63-49] = 0;
constraint statestart[1,4,63-50] = 0;
constraint statestart[1,4,63-51] = 0;
constraint statestart[1,4,63-52] = 0;
constraint statestart[1,4,63-53] = 0;
constraint statestart[1,4,63-54] = 0;
constraint statestart[1,4,63-55] = 0;
constraint statestart[1,4,63-56] = 0;
constraint statestart[1,4,63-57] = 0;
constraint statestart[1,4,63-58] = 0;
constraint statestart[1,4,63-59] = 0;
constraint statestart[1,4,63-60] = 0;
constraint statestart[1,4,63-61] = 0;
constraint statestart[1,4,63-62] = 0;
constraint statestart[1,4,63-63] = 0;
