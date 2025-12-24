function [eig_vec,eig_value,char_num_order] = lexigo_eig_real(GN)
%LEXIGO_EIG 本函数按照特征值字典序得到原方阵的复特征值和实变换阵（特征向量），char_num_order是对应特征根为实根（1）或共轭复根。
%   但是只能考虑单根和共轭复根的情形，且没有高于一阶的Jordan小块。
N2 = size(GN); N=N2(1);
char_single_index = 0; char_pair_index = 0;
[eig_vec,eig_value]=eig(GN); %求特征向量和对应特征值

[~,ind] = sort(-diag(eig_value),'ComparisonMethod','real');%特征值和特征向量按字典序从大到小排序
tmp2_eig_value = eig_value(:,ind);
tmp3_eig_value = tmp2_eig_value(ind,:);
eig_value = tmp3_eig_value;
tmp2_eig_vec = eig_vec(:,ind);
eig_vec = tmp2_eig_vec;

i = 1; j = 0;

while i <= N -1
    j = j+1;
    if sum(abs(imag(eig_vec(:,i)))) >= 1e-10
        re_tmp = real(eig_vec(:,i));
        im_tmp = imag(eig_vec(:,i));
        eig_vec(:,i) = re_tmp;
        eig_vec(:,i+1) = im_tmp;
        i=i+1;
        char_single_index = char_single_index + 1;
        char_num_order(j) = 2;
    else
        char_pair_index = char_pair_index + 1;
        char_num_order(j) = 1;
    end
    i=i+1;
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