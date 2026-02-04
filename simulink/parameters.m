clear all
clc
% parameters inetelisatiion 
k_L=175 ; k_M=0.023 ;% lift cofficient ; thrust-yaw moment gain 



l = 0.2;              % rotor arm length
m = 1.42;              % mass of QUAD
g=  9.81 ;              % gravity 
Ixx=0.03 ;              % MOI about X axis 
Iyy=0.03 ;              % MOI about Y axis 
Izz=0.04 ;              % MOI about Z axis
Ix=1/Ixx;
Iy=1/Iyy;
Iz=1/Izz;
I =diag([Ixx,Iyy,Izz]); % MOI matrix  
% QUAD is assuemed to by symmetric about all axis.


a=1; b=1 ; c=1;
K_z_d=2.50*a ;K_z_p=1.5*b ;K_z_i=0.25*c;   % altitude derivative , prportional gain
K_r_d=1.75*a ;K_r_p=6.0*b ;K_p_i=0.175*c;   % roll derivative , prportional gain
K_p_d=1.75*a ;K_p_p=6.0*b ;K_q_i=0.175*c;   % pitch derivative , prportional gain
K_y_d=1.75*a ;K_y_p=6.0*b ;K_r_i=0.175*c;   % yaw derivative , prportional gain


F_T=[ k_L      k_L       k_L      k_L      ;
      0       -k_L*l     0        k_L*l    ;
     -k_L*l    0         k_L*l    0        ;
     -k_L*k_M  k_L*k_M  -k_L*k_M  k_L*k_M ]; % force tranformation matrix  

        % effective ( decoupled )control input trassformation matrix  
F_T_i= inv(F_T);       % inverse of F_t matric , finding motor speed (w_i ^2) required 

%    1  2 3 4 5 6 7 8 9 10 11 12  
A= [ 0  0 0 1 0 0 0 0 0 0  0  0  ;% 1
     0  0 0 0 1 0 0 0 0 0  0  0  ;% 2
     0  0 0 0 0 1 0 0 0 0  0  0  ;% 3
     0  0 0 0 0 0 0 0 0 0  0  0  ;% 4
     0  0 0 0 0 0 0 0 0 0  0  0  ;% 5
     0  0 0 0 0 0 0 0 0 0  0  0  ;% 6
     0  0 0 0 0 0 0 0 0 1  0  0  ;% 7
     0  0 0 0 0 0 0 0 0 0  1  0  ;% 8
     0  0 0 0 0 0 0 0 0 0  0  1  ;% 9
     0  g 0 0 0 0 0 0 0 0  0  0  ;% 10
    -g  0 0 0 0 0 0 0 0 0  0  0  ;% 11
     0  0 0 0 0 0 0 0 0 0  0  0 ];% 12

%    1 2  3 4
B1= [ 0 0  0  0  ; %1( die to decoupled force)
     0 0  0  0  ; %2
     0 0  0  0  ; %3
     0 Ix 0  0  ; %4
     0 0  Iy 0  ; %5
     0 0  0  Iz ; %6
     0 0  0  0  ; %7
     0 0  0  0  ; %8
     0 0  0  0  ; %9
     0 0  0  0  ; %10
     0 0  0  0  ; %11
   1/m 0  0  0 ]; %12 

B=B1*F_T;  % due to motor thrust factor 
   
%    1  2 3 4 5 6 7 8 9 10 11 12  
C= [ 1  0 0 0 0 0 0 0 0 0  0  0  ;% 1
     0  1 0 0 0 0 0 0 0 0  0  0  ;% 2
     0  0 1 0 0 0 0 0 0 0  0  0  ;% 3
     0  0 0 1 0 0 0 0 0 0  0  0  ;% 4
     0  0 0 0 1 0 0 0 0 0  0  0  ;% 5
     0  0 0 0 0 1 0 0 0 0  0  0  ;% 6
     0  0 0 0 0 0 1 0 0 0  0  0  ;% 7
     0  0 0 0 0 0 0 1 0 0  0  0  ;% 8
     0  0 0 0 0 0 0 0 1 0  0  0 ];% 9         
 
D = zeros(9,4);
%sampling time 
Ts=1/120 ;

%%
%P_e--->12/12 matrix
%Q_e--->12/12 matrix
%P_x--->12/12 matrix
%P_x--->12/12 matrix
%K_x--->12/12 matrix
%% inetial parameters 
E_o =[0 0 0 0];
x_o=[0 0 0 0 0 0 0 0 0 0 0 0 ];
x_dot_int=[0,0,0];
x_int=[0,0,0];
y_trim=[0 0 0 0 0 0 x_int];
angle_dot_int=[0,0,0];
angle_int=[0,0,0];
E_int=[0 0 0 0];

Q_x =[ 1e-6*eye(6) zeros(6);zeros(6) 1e-12*eye(6)]; %12/12 matrix
R   =[ 1e-4*eye(3) zeros(3) zeros(3);zeros(3) 1e-10*eye(3) zeros(3);zeros(3) zeros(3) 1e-10*eye(3)]; % 9/9 matrix
Q_e =1e-1*(eye(4));                                 % 4/4 matrix

P_e_int=1e-2*(eye(4));
P_x_int=1e-2*(eye(12));

V_int =zeros(12,4);
x_T_int=(x_o'-V_int*(E_int'))';
P_T_int=P_x_int-V_int*P_e_int*(V_int');

%% 
Qc=eye(12);
Rc=eye(4);
k= lqr(A,B,Qc,Rc);
%%
%V_int=1e-3*ones(12,4);
%    1          2       3       4       5       6       7   8   9     10   11   12 
K_f=[0          0      0        0       0       0       0   0   K_z_p 0    0    K_z_d; %1
     K_r_p      0      0        K_r_d   0       0       0   0   0     0    0    0    ; %2
     0          K_p_p  0        0       K_p_d   0       0   0   0     0    0    0    ; %3
     0          0      K_y_p    0       0       K_y_d   0   0   0     0    0    0    ];%4
K_f_m=F_T_i*K_f;

%%
