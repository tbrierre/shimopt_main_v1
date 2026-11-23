function [date_str] = give_date(mode)
if nargin < 1
    mode = 'day';
end

switch mode
    case 'year'
        date_str = datestr(now, 'yyyy');
    case 'month'
        date_str = datestr(now, 'yyyy-mm');
    case 'day'
        date_str = datestr(now, 'yyyy-mm-dd');
    otherwise
        error('give_date:invalidMode', 'mode must be ''year'', ''month'', or ''day''.');
end

end