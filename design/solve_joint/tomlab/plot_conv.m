
function [ RES  F ] = plot_convergence( prefix , display )
% function [ RES  F ] = plot_convergence( prefix , display )

F = [];

FILE = fopen( [ prefix '.txt' ] , 'r' );

for ii = 1 : 18
    fgets( FILE );
end

start = 1;
RES = [];  TEMP  =1;
N = 0;
while   ~isempty( TEMP )   &&   ~feof(FILE)

    STR = fgets(FILE);
    
    if numel( STR ) == 1
        fgets( FILE ); % skip line
    else
        VAL = decode_string( STR );
        if isempty( VAL )
            break;
        end
        
        if start == 1
            VAL = [ VAL(1:2)  0  VAL(3:end) ];
            start = 0;
        end

        RES = [ RES  ;  [ VAL(1)   VAL(6) ] ];
        N = RES( end , 1 );
        
    end        

end

fclose( FILE );

RES(end,2)

if display
    F = figure;
    plot( RES(: , 1) , RES(: , 2) , '-o' ); box off;
    xlabel( 'Number of major iterations' );  ylabel( 'Objective value' );
    set( gca , 'FontSize' , 12 );
    set( gca , 'YScale' , 'linear' );
    print( F , '-djpeg' , '-r300' , [ prefix '.jpg' ] );
end

function   VAL = decode_string( STR )

[ VAL flag ] = str2num( STR );
REM = 1;
while flag == 0    
    [ VAL flag ] = str2num( STR( 1 : end - REM ) );    
    REM = REM + 1;
end

