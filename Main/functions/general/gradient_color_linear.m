function gradientColors = gradient_color_linear(startColor,endColor,numColors,varargin)
%GRADIENT_COLOR_LINEAR 本函数生成渐变色
%需输入起始颜色RGB三元组startColor，终止颜色RGB三元组endColor，以及所需颜色数量numColors
%输出颜色gradientColors，为numColors*3维矩阵
%仅需输入RGB值（0-255），无需将其化为0到1上的值
%也可以使用MATLAB预设颜色，仍需输入前三个变量，只是起始颜色和终止颜色不起作用

%使用方法基本为：
%gradient_color_linear(startColor,endColor,numColors)
%gradient_color_linear(startColor,endColor,numColors,'winter')

switch nargin
    case 3
        Mode = 'unassigned';
    case 4
        if ischar(varargin{1})
            Mode = 'default';
        else
            error('阿弥诺斯，请提供MATLAB预设颜色')
        end
end

switch Mode
    case 'unassigned'
        startColor = 1/255*startColor; % RGB(255, 0, 0) %渐变色函数，线性插值
        endColor = 1/255*endColor;   % RGB(0, 0, 255)
        transitionRatio = linspace(0, 1, numColors);
        gradientColors = zeros(numel(transitionRatio), 3);
        for i = 1:numel(transitionRatio)
            gradientColors(i, :) = startColor .* (1 - transitionRatio(i)) + endColor .* transitionRatio(i);
        end
    case 'default'
        colors = colormap(varargin{1});
        gradientColors = interp1(1:size(colors, 1), colors, linspace(1, size(colors, 1), numColors), 'linear');
end
end
%  ......................我佛慈悲......................
%                        _oo0oo_
%                       o8888888o
%                       88" . "88
%                       (| -_- |)
%                       0\  =  /0
%                     ___/`---'\___
%                   .' \\|     |// '.
%                  / \\|||  :  |||// \
%                 / _||||| -卍-|||||- \
%                |   | \\\  -  /// |   |
%                | \_|  ''\---/''  |_/ |
%                \  .-\__  '-'  ___/-. /
%              ___'. .'  /--.--\  `. .'___
%           ."" '<  `.___\_<|>_/___.' >' "".
%          | | :  `- \`.;`\ _ /`;.`/ - ` : | |
%          \  \ `_.   \_ __\ /__ _/   .-` /  /
%      =====`-.____`.___ \_____/___.-`___.-'=====
%                        `=---='
%
% ..................佛祖开光，永无BUG...................