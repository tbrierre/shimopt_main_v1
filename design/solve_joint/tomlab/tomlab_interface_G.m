

function DF = tomlab_interface_G( X, Prob , FUN )
% interface function for TOMLAB, returns the gradient alone
% 

[ F DF ] = FUN( X );

        