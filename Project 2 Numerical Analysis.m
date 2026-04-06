close all
clear all
clc
%-----------------------------qustion 1-----------------------------------%
% Newton-Raphson Method with q=1
a=1;
b=5;
I1=207961954;
I2=322635004;
x0 = a + ((I1)/(I1+I2))*(b-a); % initial guess
s=3^(1/4); % real solution
x_pre = x0;
x = x0;
threshold = 10^-12; % Error tolerance
k=0; % counter for number of iterations
% Difining the functions f,f' for the iterative step
f = (x_pre)^4 -3; 
f_prime = 4*(x_pre)^3;
% Difining the Errors for later anlysis
Error = abs(x - s);
RelativeError = abs(x - x_pre);
Error_Vector = [];
ln_en_Vector = [];
ln_en_pre_Vector = [];
ln_en_pre_Vector(1)=log(Error);
m=1; % error vector index
RelativeError_Vector = [];
x_vector = [];
% iterative loop until the solution converges
while Error > threshold
    x_pre = x;
    f = (x_pre)^4 -3;
    f_prime = 4*(x_pre)^3;
    k = k+1;
    m=m+1;
    x = x_pre - (f/f_prime); % Approximate solution after k iterations
    Error = abs(x - s);
    RelativeError = abs(x - x_pre);
    % creating Relative Error vectors for later use
    Error_Vector(k) = Error;
    ln_en_Vector(k) = log(Error);
    ln_en_pre_Vector(m) = log(Error);
    RelativeError_Vector(k) = RelativeError;
    x_vector(k) = x;
end
ln_en_pre_Vector = ln_en_pre_Vector(1:7); % ln vector for the plot

% Creating the graph
figure;
plot(ln_en_pre_Vector,ln_en_Vector,'--*',LineWidth = 3) % Relative Error Follower
title("log(En) as function of log(En-1)"); % plot title
xlabel("log(En-1)"); % x-axis
ylabel("log(En)"); % y-axis
grid on

%-----------------------------qustion 2-----------------------------------%
% String Method
a=1;
b=5;
I1=207961954;
I2=322635004;
x0 = a + ((I1)/(I1+I2))*(b-a); % initial guess number 1
x1 = x0 + ((I1)/(I1+I2))*(b-x0); % initial guess number 2
s=3^(1/4); % real solution
x_pre_pre = x0;
E0 = abs(x_pre_pre - s); % error 0
x_pre = x1;
E1 = abs(x_pre - s); % error 1
x = x1;
threshold = 10^-12; % Error tolerance
k=0; % iterations counter
% Difining the Errors for later anlysis
Error = abs(x - s);
RelativeError = abs(x - x_pre);
Error_Vector = [];
ln_en_Vector = [];
ln_en_pre_Vector = [];
ln_en_pre_Vector(1)=log(E0);
ln_en_pre_Vector(2)=log(E1);
ln_en_Vector(1)=log(E1);
m=1; % index
j=2; % index
RelativeError_Vector = [];
x_vector = [];
% iterative loop until the solution converges
while Error > threshold
    % Difining the functions f for the iterative step
    f_pre = (x_pre)^4 -3;
    f_pre_pre = (x_pre_pre)^4 -3;
    k = k+1;
    m=m+1;
    j=j+1;
    x = x_pre - ((x_pre - x_pre_pre)/(f_pre - f_pre_pre))*f_pre; % Approximate solution after k iterations
    Error = abs(x - s);
    RelativeError = abs(x - x_pre);
    % creating Relative Error vectors for later use
    Error_Vector(k) = Error;
    ln_en_Vector(m) = log(Error);
    ln_en_pre_Vector(j) = log(Error);
    RelativeError_Vector(k) = RelativeError;
    x_vector(k) = x;
    x_pre_pre = x_pre;
    x_pre = x;
end
ln_en_pre_Vector = ln_en_pre_Vector(1:11); % ln vector for the plot

% Creating the graph
figure;
plot(ln_en_pre_Vector,ln_en_Vector,'--*',LineWidth = 3) % Relative Error Follower
title("log(En) as function of log(En-1)"); % plot title
xlabel("log(En-1)"); % x-axis
ylabel("log(En)"); % y-axis
grid on

%-----------------------------qustion 3a----------------------------------%
% Newton-Raphson Method with q=1
x0 = 5; % initial guess
s=2; % real solution
x_pre = x0;
x=x_pre;
% Difining the functions f,f' for the iterative step
f = (x_pre)^5 - 6*(x_pre)^4 + 14*(x_pre)^3 - 20*(x_pre)^2 + 24*(x_pre) - 16;
f_prime = 5*(x_pre)^4 - 24*(x_pre)^3 + 42*(x_pre)^2 - 40*(x_pre) + 24;
% Difining the stopping condition
test = abs(f/f_prime);
threshold = 10^-12; % Error tolerance
k=0; % iterations counter
% Difining the Errors for later anlysis
Error = abs(x - s);
RelativeError = abs(x - x_pre);
Error_Vector = [];
RelativeError_Vector = [];
ln_en_Vector = [];
ln_en_pre_Vector = [];
ln_en_pre_Vector(1)=log(Error);
m=1; % index
x_vector = [];
% iterative loop until the solution converges
while test > threshold
    k = k+1;
    m=m+1;
    x = x_pre - (f/f_prime); % Approximate solution after k iterations
    Error = abs(x - s);
    RelativeError = abs(x - x_pre);
    % creating Relative Error vectors for later use
    Error_Vector(k) = Error;
    ln_en_Vector(k) = log(Error);
    ln_en_pre_Vector(m) = log(Error);
    RelativeError_Vector(k) = RelativeError;
    x_vector(k) = x;
    x_pre = x;
    f = (x_pre)^5 - 6*(x_pre)^4 + 14*(x_pre)^3 - 20*(x_pre)^2 + 24*(x_pre) - 16;
    f_prime = 5*(x_pre)^4 - 24*(x_pre)^3 + 42*(x_pre)^2 - 40*(x_pre) + 24;
    test = abs(f/f_prime);
end
ln_en_pre_Vector = ln_en_pre_Vector(1:32); % ln vector for the plot

% Creating the graph
figure;
plot(ln_en_pre_Vector,ln_en_Vector,'--*',LineWidth = 3) % Relative Error Follower
title("log(En) as function of log(En-1)"); % plot title
xlabel("log(En-1)"); % x-axis
ylabel("log(En)"); % y-axis
grid on

%-----------------------------qustion 3b----------------------------------%
% Newton-Raphson Method with an unknown q
x0 = 5; % initial guess
s=2; % real solution
x_pre = x0;
x=x_pre;
% Difining the functions f,f',f'',u,u' for the iterative step
f = (x_pre)^5 - 6*(x_pre)^4 + 14*(x_pre)^3 - 20*(x_pre)^2 + 24*(x_pre) - 16;
f_prime = 5*(x_pre)^4 - 24*(x_pre)^3 + 42*(x_pre)^2 - 40*(x_pre) + 24;
f_prime_prime = 20*(x_pre)^3 - 72*(x_pre)^2 + 84*(x_pre) - 40;
u = f/f_prime;
u_prime = 1 - ((f*f_prime_prime) / ((f_prime)^2));
% Difining the stopping condition
test = abs(u/u_prime);
threshold = 10^-12; % Error tolerance
k=0; % iterations counter
% Difining the Errors for later anlysis
Error = abs(x - s);
RelativeError = abs(x - x_pre);
Error_Vector = [];
RelativeError_Vector = [];
ln_en_Vector = [];
ln_en_pre_Vector = [];
ln_en_pre_Vector(1)=log(Error);
m=1; % index
x_vector = [];
% iterative loop until the solution converges
while test > threshold
    k = k+1;
    m=m+1;
    x = x_pre - (u/u_prime); % Approximate solution after k iterations
    Error = abs(x - s);
    RelativeError = abs(x - x_pre);
    % creating Relative Error vectors for later use
    Error_Vector(k) = Error;
    ln_en_Vector(k) = log(Error);
    ln_en_pre_Vector(m) = log(Error);
    RelativeError_Vector(k) = RelativeError;
    x_vector(k) = x;
    x_pre = x;
    f = (x_pre)^5 - 6*(x_pre)^4 + 14*(x_pre)^3 - 20*(x_pre)^2 + 24*(x_pre) - 16;
    f_prime = 5*(x_pre)^4 - 24*(x_pre)^3 + 42*(x_pre)^2 - 40*(x_pre) + 24;
    f_prime_prime = 20*(x_pre)^3 - 72*(x_pre)^2 + 84*(x_pre) - 40;
    u = f/f_prime;
    u_prime = 1 - ((f*f_prime_prime) / ((f_prime)^2));
    test = abs(u/u_prime); 
end
ln_en_pre_Vector = ln_en_pre_Vector(1:6); % ln vector for the plot

% Creating the graph
figure;
plot(ln_en_pre_Vector,ln_en_Vector,'--*',LineWidth = 3) % Relative Error Follower
title("log(En) as function of log(En-1)"); % plot title
xlabel("log(En-1)"); % x-axis
ylabel("log(En)"); % y-axis
grid on

%-----------------------------qustion 3c----------------------------------%
% Newton-Raphson Method with q=3
x0 = 5; % initial guess
s=2; % real solution
q=3;
x_pre = x0;
x=x_pre;
% Difining the functions f,f' for the iterative step
f = (x_pre)^5 - 6*(x_pre)^4 + 14*(x_pre)^3 - 20*(x_pre)^2 + 24*(x_pre) - 16;
f_prime = 5*(x_pre)^4 - 24*(x_pre)^3 + 42*(x_pre)^2 - 40*(x_pre) + 24;
% Difining the stopping condition
test = abs(q*(f/f_prime));
threshold = 10^-12; % Error tolerance
k=0; % iterations counter
% Difining the Errors for later anlysis
Error = abs(x - s);
RelativeError = abs(x - x_pre);
Error_Vector = [];
RelativeError_Vector = [];
ln_en_Vector = [];
ln_en_pre_Vector = [];
ln_en_pre_Vector(1)=log(Error);
m=1; % index
x_vector = [];
% iterative loop until the solution converges
while test > threshold
    k = k+1;
    m=m+1;
    x = x_pre - (q*(f/f_prime)); % Approximate solution after k iterations
    Error = abs(x - s);
    RelativeError = abs(x - x_pre);
    % creating Relative Error vectors for later use
    Error_Vector(k) = Error;
    ln_en_Vector(k) = log(Error);
    ln_en_pre_Vector(m) = log(Error);
    RelativeError_Vector(k) = RelativeError;
    x_vector(k) = x;
    x_pre = x;
    f = (x_pre)^5 - 6*(x_pre)^4 + 14*(x_pre)^3 - 20*(x_pre)^2 + 24*(x_pre) - 16;
    f_prime = 5*(x_pre)^4 - 24*(x_pre)^3 + 42*(x_pre)^2 - 40*(x_pre) + 24;
    test = abs(q*(f/f_prime)); 
end
ln_en_pre_Vector = ln_en_pre_Vector(1:4); % ln vector for the plot
ln_en_Vector = ln_en_Vector(1:4); % ln vector for the plot

% Creating the graph
figure;
plot(ln_en_pre_Vector,ln_en_Vector,'--*',LineWidth = 3) % Relative Error Follower
title("log(En) as function of log(En-1)"); % plot title
xlabel("log(En-1)"); % x-axis
ylabel("log(En)"); % y-axis
grid on

%-----------------------------qustion 4a----------------------------------%
% Fixed Point Iteration Method
x0 = pi/2; % initial guess
s = 1.89549426703364; % real solution
x_pre = x0;
Error0 = abs(x_pre - s);
% Difining the function g for the iterative step
g = 2*sin(x_pre);
x = g;
% Difining the Errors for later anlysis
Error1 = abs(x - s);
RelativeError = abs(x - x_pre);
Error_Vector = [];
Error_Vector(1) = Error1;
RelativeError_Vector = [];
RelativeError_Vector(1) = RelativeError;
ln_en_Vector = [];
ln_en_Vector(1) = log(Error1);
ln_en_pre_Vector = [];
ln_en_pre_Vector(1)=log(Error0);
ln_en_pre_Vector(2)=log(Error1);
x_vector = [];
x_vector(1) = x;
threshold = 10^-12; % Error tolerance
k=1; % iterations counter
m=2; % index
% iterative loop until the solution converges
while RelativeError > threshold
    k = k+1;
    m=m+1;
    x_pre = x;
    g = 2*sin(x_pre);
    x = g;
    Error = abs(x - s);
    RelativeError = abs(x - x_pre);
    % creating Relative Error vectors for later use
    Error_Vector(k) = Error;
    ln_en_Vector(k) = log(Error);
    ln_en_pre_Vector(m) = log(Error);
    RelativeError_Vector(k) = RelativeError;
    x_vector(k) = x;
end
ln_en_pre_Vector = ln_en_pre_Vector(1:60); % ln vector for the plot

% Creating the graph
figure;
plot(ln_en_pre_Vector,ln_en_Vector,'--*',LineWidth = 3) % Relative Error Follower
title("log(En) as function of log(En-1)"); % plot title
xlabel("log(En-1)"); % x-axis
ylabel("log(En)"); % y-axis
grid on

% Creating the table
x_vector = transpose(x_vector);
Error_Vector = transpose(Error_Vector);
RelativeError_Vector = transpose(RelativeError_Vector);
n_vector = [1:1:60];
n_vector = transpose(n_vector);
A = n_vector;
B = x_vector;
C = Error_Vector;
D = RelativeError_Vector;
T = table(A, B, C, D);
T.Properties.VariableNames = {'Iterations', 'x_n', 'ε_n=|x_n-s|', '|x_n-x_(n-1)|'};
format long
disp(T);

%-----------------------------qustion 4b----------------------------------%
% Newton-Raphson Method with q=1
x0 = pi/2; % initial guess
s = 1.89549426703364; % real solution
x_pre = x0;
x=x_pre;
% Difining the functions f,f' for the iterative step
f = (x_pre) - 2*sin(x_pre);
f_prime = 1 - 2*cos(x_pre);
% Difining the stopping condition
test = abs(f/f_prime);
threshold = 10^-12; % Error tolerance
k=0; % iterations counter
% Difining the Errors for later anlysis
Error = abs(x - s);
RelativeError = abs(x - x_pre);
Error_Vector = [];
RelativeError_Vector = [];
ln_en_Vector = [];
ln_en_pre_Vector = [];
ln_en_pre_Vector(1)=log(Error);
m=1;% index
x_vector = [];
% iterative loop until the solution converges
while test > threshold
    k = k+1;
    m=m+1;
    x = x_pre - (f/f_prime); % Approximate solution after k iterations
    Error = abs(x - s);
    RelativeError = abs(x - x_pre);
    % creating Relative Error vectors for later use
    Error_Vector(k) = Error;
    ln_en_Vector(k) = log(Error);
    ln_en_pre_Vector(m) = log(Error);
    RelativeError_Vector(k) = RelativeError;
    x_vector(k) = x;
    x_pre = x;
    f = (x_pre) - 2*sin(x_pre);
    f_prime = 1 - 2*cos(x_pre);
    test = abs(f/f_prime);
end
ln_en_pre_Vector = ln_en_pre_Vector(1:5); % ln vector for the plot

% Creating the graph
figure;
plot(ln_en_pre_Vector,ln_en_Vector,'--*',LineWidth = 3) % Relative Error Follower
title("log(En) as function of log(En-1)"); % plot title
xlabel("log(En-1)"); % x-axis
ylabel("log(En)"); % y-axis
grid on

%-----------------------------qustion 4d----------------------------------%
% Fixed Point Iteration Method
x0 = 1/2; % initial guess
s = 0;  % real solution
x_pre = x0;
Error0 = abs(x_pre - s);
% Difining the function g for the iterative step
g = asin(x_pre/2);
x = g;
% Difining the Errors for later anlysis
Error1 = abs(x - s);
RelativeError = abs(x - x_pre);
Error_Vector = [];
Error_Vector(1) = Error1;
RelativeError_Vector = [];
RelativeError_Vector(1) = RelativeError;
ln_en_Vector = [];
ln_en_Vector(1) = log(Error1);
ln_en_pre_Vector = [];
ln_en_pre_Vector(1)=log(Error0);
ln_en_pre_Vector(2)=log(Error1);
x_vector = [];
x_vector(1) = x;
threshold = 10^-12; % Error tolerance
k=1; % iterations counter
m=2; % index
% iterative loop until the solution converges
while RelativeError > threshold
    k = k+1;
    m=m+1;
    x_pre = x;
    g = asin(x_pre/2);
    x = g;
    Error = abs(x - s);
    RelativeError = abs(x - x_pre);
    % creating Relative Error vectors for later use
    Error_Vector(k) = Error;
    ln_en_Vector(k) = log(Error);
    ln_en_pre_Vector(m) = log(Error);
    RelativeError_Vector(k) = RelativeError;
    x_vector(k) = x;
end
ln_en_pre_Vector = ln_en_pre_Vector(1:39); % ln vector for the plot

% Creating the graph
figure;
plot(ln_en_pre_Vector,ln_en_Vector,'--*',LineWidth = 3) % Relative Error Follower
title("log(En) as function of log(En-1)"); % plot title
xlabel("log(En-1)"); % x-axis
ylabel("log(En)"); % y-axis
grid on

% Creating the table
x_vector = transpose(x_vector);
Error_Vector = transpose(Error_Vector);
RelativeError_Vector = transpose(RelativeError_Vector);
n_vector = [1:1:39];
n_vector = transpose(n_vector);
A = n_vector;
B = x_vector;
C = Error_Vector;
D = RelativeError_Vector;
T = table(A, B, C, D);
T.Properties.VariableNames = {'Iterations', 'x_n', 'ε_n=|x_n-s|', '|x_n-x_(n-1)|'};
format long
disp(T);