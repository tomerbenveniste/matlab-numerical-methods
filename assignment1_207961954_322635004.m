close all
clear all
clc

%1.A Find Approximent Solution using Gauss-Seidel (h=pi/5M)
A= zeros(18,18);
M= 18;
roh= 1;
h = pi*roh/(5*M);
% creating A matrix
for m = 1:18
    for n = 1:18
        r= sqrt((h+ roh*sin(m*pi/M)-roh*sin(n*pi/M))^2 + ...
            (roh*cos(m*pi/M)-roh*cos(n*pi/M))^2);
        A(m,n)= 1/(4*pi.*r);
    end
end
figure;
imagesc(A);
colorbar;
title('Matrix A for h=pi*roh/(5*M)');
q= [2;0;7;9;6;1;9;5;4;3;2;2;6;3;5;0;0;4];
v = A*q;
A_inv = inv(A);
K_A = max(sum(abs(A)))*max(sum(abs(A_inv))); % calculate condition number
% calculate D, L, U, Q, G (according to Gauss-Seidel)
D = diag(diag(A));
L = tril(A) - D;
Q = L + D;
Q_inv = inv(Q);
U = triu(A) - D;
G = (-1)*Q_inv*U;
G_norm = max(sum(abs(G)));

q_ = zeros(18,1);
q_pre = zeros(18,1);
threshold = 10^(-3);  % for Relative Error
RelativeError = max(abs(q-q_))/ max(abs(q));
k = 0;
%creating vectors to save the data for the graph
RelativeDist_vec1 = []; 
RelativeError_vec1 = [];
%Gauss-Seidel method loop
while RelativeError > threshold
    q_pre = q_;
    k = k + 1;
    % loop for Front assignment method (explained in detail in the PDF)
    for m = 1:M 
    q_(m) = ((-1).*U(m:m,:)*q_pre + v(m) - L(m:m,:)*q_)/A(m,m);
    end
    RelativeDist_vec1(k) = max(abs(q_-q_pre))/ max(abs(q_pre));
    RelativeError_vec1(k) = max(abs(q-q_))/ max(abs(q));
    RelativeError = max(abs(q-q_))/ max(abs(q));
end
% because the first is infinity so it cant be desplayed on the graph
RelativeDist_vec1 = RelativeDist_vec1(2:end);  
dk = 1; % k is Natural number
k_error1 = 1:dk:length(RelativeError_vec1); % k vector (1 to 6)
k_dist1 = 2:dk:length(RelativeError_vec1); % k vector (2 to 6)


%1.B.1  Find Approximent Solution using Gauss-Seidel (h=pi/2M)
A= zeros(18,18);
M= 18;
roh= 1;
h = pi*roh/(2*M);
% creating A matrix
for m = 1:18
    for n = 1:18
        r= sqrt((h+ roh*sin(m*pi/M)-roh*sin(n*pi/M))^2 + ...
            (roh*cos(m*pi/M)-roh*cos(n*pi/M))^2);
        A(m,n)= 1/(4*pi.*r);
    end
end
figure;
imagesc(A);
colorbar;
title('Matrix A for h=pi*roh/(2*M)');
q= [2;0;7;9;6;1;9;5;4;3;2;2;6;3;5;0;0;4];
v = A*q;
A_inv = inv(A);
K_A = max(sum(abs(A)))*max(sum(abs(A_inv)));% calculate condition number
% calculate D, L, U, Q, G (according to Gauss-Seidel)
D = diag(diag(A));
L = tril(A) - D;
Q = L + D;
Q_inv = inv(Q);
U = triu(A) - D;
G = (-1)*Q_inv*U;
G_norm = max(sum(abs(G)));

q_ = zeros(18,1);
q_pre = zeros(18,1);
threshold = 10^(-3);  % for Relative Error
RelativeError = max(abs(q-q_))/ max(abs(q)); 
k = 0;
%creating vectors to save the data for the graph
RelativeDist_vec2 = [];
RelativeError_vec2 = [];
%Gauss-Seidel method loop
while RelativeError > threshold
    q_pre = q_;
    k = k + 1;
    % loop for Front assignment method (explained in detail in the PDF)
    for m = 1:M 
    q_(m) = ((-1).*U(m:m,:)*q_pre + v(m) - L(m:m,:)*q_)/A(m,m);
    end
    RelativeDist_vec2(k) = max(abs(q_-q_pre))/ max(abs(q_pre));
    RelativeError_vec2(k) = max(abs(q-q_))/ max(abs(q));
    RelativeError = max(abs(q-q_))/ max(abs(q));
end

% because the first is infinity so it cant be desplayed on the graph
RelativeDist_vec2 = RelativeDist_vec2(2:end);
dk = 1; % k is Natural number
k_error2 = 1:dk:length(RelativeError_vec2); % k vector (1 to 6)
k_dist2 = 2:dk:length(RelativeError_vec2); % k vector (2 to 6)


%1.B.2  Find Approximent Solution using Gauss-Seidel (h=pi/M)
A= zeros(18,18);
M= 18;
roh= 1;
h = pi*roh/M;
% creating A matrix
for m = 1:18
    for n = 1:18
        r= sqrt((h+ roh*sin(m*pi/M)-roh*sin(n*pi/M))^2 + ...
            (roh*cos(m*pi/M)-roh*cos(n*pi/M))^2);
        A(m,n)= 1/(4*pi.*r);
    end
end
figure;
imagesc(A);
colorbar;
title('Matrix A for h=pi*roh/M');
q= [2;0;7;9;6;1;9;5;4;3;2;2;6;3;5;0;0;4];
v = A*q;
A_inv = inv(A);
K_A = max(sum(abs(A)))*max(sum(abs(A_inv)));% calculate condition number
% calculate D, L, U, Q, G (according to Gauss-Seidel)
D = diag(diag(A));
L = tril(A) - D;
Q = L + D;
Q_inv = inv(Q);
U = triu(A) - D;
G = (-1)*Q_inv*U;
G_norm = max(sum(abs(G)));

q_ = zeros(18,1);
q_pre = zeros(18,1);
threshold = 10^(-3);  % for Relative Error
RelativeError = max(abs(q-q_))/ max(abs(q));
k = 0;
%creating vectors to save the data for the graph
RelativeDist_vec3 = [];
RelativeError_vec3 = [];
%Gauss-Seidel method loop
while RelativeError > threshold
    q_pre = q_;
    k = k + 1;
    % loop for Front assignment method (explained in detail in the PDF)
    for m = 1:M 
    q_(m) = ((-1).*U(m:m,:)*q_pre + v(m) - L(m:m,:)*q_)/A(m,m);
    end
    RelativeDist_vec3(k) = max(abs(q_-q_pre))/ max(abs(q_pre));
    RelativeError_vec3(k) = max(abs(q-q_))/ max(abs(q));
    RelativeError = max(abs(q-q_))/ max(abs(q));
end

% because the first is infinity so it cant be desplayed on the graph
RelativeDist_vec3 = RelativeDist_vec3(2:end);
dk = 1; % k is Natural number
k_error3 = 1:dk:length(RelativeError_vec3); % k vector (1 to 6)
k_dist3 = 2:dk:length(RelativeError_vec3); % k vector (2 to 6)



% Question 1.C - Jacobi Method
A= zeros(18,18);
M= 18;
roh= 1;
h = pi*roh/(5*M);
% Creating the Matrix A
for m = 1:M
    for n = 1:M
        r= sqrt((h+ roh*sin(m*pi/M)-roh*sin(n*pi/M))^2 + ...
            (roh*cos(m*pi/M)-roh*cos(n*pi/M))^2);
        A(m,n)= 1/(4*pi.*r);
    end
end
% Displaying Matrix A
figure;
imagesc(A)
colorbar
title("Matrix A for h = pi*roh/(5*M)");
q= [2;0;7;9;6;1;9;5;4;3;2;2;6;3;5;0;0;4]; % Exact solution - ID vector
% Using the Jacobi Method to find Matrix G and Vector C using the matrices
% D, L, U.
v = A*q;
D = diag(diag(A));
L = tril(A) - D;
U = triu(A) - D;
Q = D; % Q is chosen to be the diagonal part of Matrix A
InvD = inv(D); % Inverted D Matrix
G = (-1).*InvD*(L + U);
C = InvD*v;
q_pre = zeros(18,1); % Initial condition of q_(0) = 0 
q_ = zeros(18,1);
k = 0; % Iterations counter
threshold = 10^-3; % Error tolerance
RelativeError = max(abs(q - q_)) / max(abs(q)); % Relative Error deinition
% creating Relative Error vectors for use in the graph later
RelativeErrorFollower_Vector = [];
RelativeError_Vector = [];
% Itarative section, he loop runs until a solution converges within the error tolerance
while RelativeError > threshold
    q_pre = q_;
    k = k+1;
    q_ = G*q_pre + C; % Approximate solution after k iterations
    RelativeError = max(abs(q - q_)) / max(abs(q));
    % creating Relative Error vectors for later use
    RelativeErrorFollower_Vector(k) = max(abs(q_ - q_pre)) / max(abs(q_pre));
    RelativeError_Vector(k) = RelativeError;
end
% Converging Condition. Calculated for indication if the solution will
% converge or not - NormInf(G).
Gnorm = max(sum(abs(G))); % NormInf(G)
% Variables for Relative Error graph
dk4 = 1:15243;
y14 = dk4.*RelativeErrorFollower_Vector;
y24 = dk4.*RelativeError_Vector;


% Question 1.D - Jacobi Method
A= zeros(18,18);
M= 18;
roh= 1;
h = pi*roh/(5*M);
% Creating the Matrix A
for m = 1:M
    for n = 1:M
        r= sqrt((h+ roh*sin(m*pi/M)-roh*sin(n*pi/M))^2 + ...
            (roh*cos(m*pi/M)-roh*cos(n*pi/M))^2);
        A(m,n)= 1/(4*pi.*r^2);
    end
end
% Displaying Matrix A
figure;
imagesc(A)
colorbar
title("Matrix A for h = pi*roh/(5*M)");
q= [2;0;7;9;6;1;9;5;4;3;2;2;6;3;5;0;0;4];
% Using the Jacobi Method to find Matrix G and Vector C using the matrices
% D, L, U.
v = A*q;
D = diag(diag(A));
L = tril(A) - D;
U = triu(A) - D;
Q = D; % Q is chosen to be the diagonal part of Matrix A
InvD = inv(D); % Inverted D Matrix
G = (-1).*InvD*(L + U);
C = InvD*v;
q_pre = zeros(18,1); % Initial condition of q_(0) = 0 
q_ = zeros(18,1);
k = 0; % Iterations counter
threshold = 10^-3; % Error tolerance
RelativeError = max(abs(q - q_)) / max(abs(q));
RelativeErrorFollower_Vector = [];
RelativeError_Vector = [];
while RelativeError > threshold
    q_pre = q_;
    k = k+1;
    q_ = G*q_pre + C; % Approximate solution after k iterations
    RelativeError = max(abs(q - q_)) / max(abs(q)); % Relative Error deinition
    % creating Relative Error vectors for later use
    RelativeErrorFollower_Vector(k) = max(abs(q_ - q_pre)) / max(abs(q_pre));
    RelativeError_Vector(k) = RelativeError;
end
% Converging Condition. Calculated for indication if the solution will
% converge or not - NormInf(G).
Gnorm = max(sum(abs(G))); % NormInf(G)
% Variables for Relative Error graph
dk5 = 1:3;
y15 = dk5.*RelativeErrorFollower_Vector;
y25 = dk5.*RelativeError_Vector;



% Creating the graph
figure;
sgtitle('Approximent Solution using Gauss-Seidel\Jacobi')
subplot(3,2,1);
semilogy(k_error1,RelativeError_vec1,'--*',LineWidth=2);
hold on;
semilogy(k_dist1,RelativeDist_vec1,'--*',LineWidth=2);
grid on;
xlabel('Iterations');
title('Gauss-Seidel (h=pi/5M)');
legend('Relative Error','Relative Distance');

subplot(3,2,2);
semilogy(k_error2,RelativeError_vec2,'--*',LineWidth=2);
hold on;
semilogy(k_dist2,RelativeDist_vec2,'--*',LineWidth=2);
grid on;
xlabel('Iterations');
title('Gauss-Seidel (h=pi/2M');
legend('Relative Error','Relative Distance');

subplot(3,2,3);
semilogy(k_error3,RelativeError_vec3,LineWidth=2);
hold on;
semilogy(k_dist3,RelativeDist_vec3,LineWidth=2);
grid on;
xlabel('Iterations');
title('Gauss-Seidel (h=pi/M');
legend('Relative Error','Relative Distance');

subplot(3,2,4);
semilogy(dk4,y14,LineWidth = 6) % Relative Error Follower
hold on
semilogy(dk4,y24,LineWidth = 6) % Relative Error
hold on
legend("Relative Error Follower", "Relative Error"); % names for each graph
title("Jacobi (h=pi/5M)"); % plot title
xlabel("Iterations"); % x-axis
grid on

subplot(3,2,5);
semilogy(dk5,y15,'--*',LineWidth = 3) % Relative Error Follower
hold on
semilogy(dk5,y25,'--*',LineWidth = 3) % Relative Error
hold on
legend("Relative Error Follower", "Relative Error"); % names for each graph
title("Jacobi for different A (h=pi/5M)"); % plot title
xlabel("Iterations"); % x-axis
grid on
movegui;




%2.A  Find Approximent Solution using least Squares (h=10pi/M)
A= zeros(18,18);
M= 18;
roh= 1;
h = 10*pi*roh/M;
% creating A matrix
for m = 1:18
    for n = 1:18
        r= sqrt((h+ roh*sin(m*pi/M)-roh*sin(n*pi/M))^2 + ...
            (roh*cos(m*pi/M)-roh*cos(n*pi/M))^2);
        A(m,n)= 1/(4*pi.*r);
    end
end
q= [2;0;7;9;6;1;9;5;4;3;2;2;6;3;5;0;0;4];
v = A*q;
A_det = det(A);
A_inv = inv(A);
K_A = max(sum(abs(A)))*max(sum(abs(A_inv)));
A_trans = transpose(A);
% calculate q with least Squares method
q_ = (inv(A_trans*A))*A_trans*v;
RelativeError = max(abs(q-q_))/ max(abs(q));


%2.B  Find Approximent Solution using least Squares for different h
A= zeros(18,18);
M= 18;
roh= 1;
q= [2;0;7;9;6;1;9;5;4;3;2;2;6;3;5;0;0;4];
%creating vectors to save the data for the graph
A_det_vec =[];
RelativeError_vec = [];
h_str = {'10*pi*roh/M', '5*pi*roh/M', '2*pi*roh/M', 'pi*roh/(2*M)', 'pi*roh/(5*M)'};
k = 0;
% creating A matrix for different h, find det and relative error
for h = [10*pi*roh/M 5*pi*roh/M 2*pi*roh/M pi*roh/(2*M) pi*roh/(5*M)]
    k = k + 1;
    for m = 1:18
        for n = 1:18
            r= sqrt((h+ roh*sin(m*pi/M)-roh*sin(n*pi/M))^2 + ...
                (roh*cos(m*pi/M)-roh*cos(n*pi/M))^2);
            A(m,n)= 1/(4*pi.*r);
        end
     end
     figure;
     imagesc(A);
     colorbar;
     title('Matrix A for h=', h_str{k});
     % insert abs of A matrix det to the vector (for the garph)
     A_det_vec(k) = abs(det(A));
     v = A*q;
     A_trans = transpose(A);
     % calculate q with least Squares method
     q_ = (inv(A_trans*A))*A_trans*v; 
     % insert Relative error to the vector (for the garph)
     RelativeError_vec(k) = max(abs(q-q_))/ max(abs(q));
end    
h_vec = [10*pi*roh/M 5*pi*roh/M 2*pi*roh/M pi*roh/(2*M) pi*roh/(5*M)];
figure;
sgtitle('Approximent Solution using Least Squares')
subplot(1,2,1);
semilogy(h_vec,A_det_vec,'--*',LineWidth=2);
grid on;
xlabel('h');
title('det(A)-abs');
subplot(1,2,2);
semilogy(h_vec,RelativeError_vec,'--*',LineWidth=2);
grid on;
xlabel('h');
title('Relative Error');
movegui;

