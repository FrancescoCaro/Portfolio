function [F,DF]=shellFun(X,z,W,B,N,L,par)
% shell function, gives back the loss (vector of residuals) F and its
% gradient DF

x = struct('f',X,'dx',ones(size(X)));

loss_grad = dL(x,z,W,B,N,L,par); % struct with the loss and its gradient

% gradient
DF = zeros(loss_grad.dx_size);
index = sub2ind(loss_grad.dx_size,loss_grad.dx_location(:,1),loss_grad.dx_location(:,2));
DF(index) = loss_grad.dx;

% residuals
F = loss_grad.f;
