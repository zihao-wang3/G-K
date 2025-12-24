function dy=KF_cloud_rain(a,b,c,d,s1,s2,tau,dim,N,GammaN,x_bar,y_bar,y)
FN=zeros(N*dim,1);
for j=1:N*dim
    jq1=jq(dim,j); jr1=jr(dim,j);
    tmp1=GK_Nonlinear_component2(dim,N,y);
    tmp2=fun_gen_KF_MAT_nonlinear1(a,b,c,d,s1,s2,tau,x_bar,y_bar,tmp1(1),tmp1(2))+fun_gen_KF_MAT_nonlinear2(a,b,c,d,s1,s2,tau,x_bar,y_bar,tmp1(1),tmp1(2));
    FN(j)=1/K_norm(jq1)^2*tmp2(jr1);
end
dy=GammaN*y+FN;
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