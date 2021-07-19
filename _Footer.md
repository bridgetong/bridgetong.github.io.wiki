```function T=Transtionmatrix(elementnumber,informlist_element)
%该函数计算单元的转换矩阵
%输入单元信息列阵informent_element、单元编号elementnumber
%输出单元转换矩阵
if informlist_element(elementnumber,2)==1
    L=sqrt((informlist_element(elementnumber,8)-informlist_element(elementnumber,6))^2+...
        (informlist_element(elementnumber,7)-informlist_element(elementnumber,5))^2);
    C=(informlist_element(elementnumber,7)-informlist_element(elementnumber,5))/L;
    S=(informlist_element(elementnumber,8)-informlist_element(elementnumber,6))/L;
    T=[C S 0 0 0 0; -S C 0 0 0 0;0 0 1 0 0 0;0 0 0 C S 0;0 0 0 -S C 0;0 0 0 0 0 1];
else
    L=sqrt((informlist_element(elementnumber,8)-informlist_element(elementnumber,6))^2+...
        (informlist_element(elementnumber,7)-informlist_element(elementnumber,5))^2);
    C=(informlist_element(elementnumber,7)-informlist_element(elementnumber,5))/L;
    S=(informlist_element(elementnumber,8)-informlist_element(elementnumber,6))/L;
    T=[C S 0 0; -S C 0 0;0 0 C S;0 0 -S C];
end
end
function k=element_Stiffness(E,A,I,informlist_element,elementnumber)
%该函数计算单元在整体坐标系下的刚度矩阵，根据单元类型分别计算。
%输入弹性模量E，横截面积A，单元信息列表informlist_element
%输出单元刚度矩阵，如果为链杆单元，单元刚度矩阵为k(4X4)，如果为梁单元，单元刚度矩阵为k(6X6)
L=sqrt((informlist_element(elementnumber,8)-informlist_element(elementnumber,6))^2+...
    (informlist_element(elementnumber,7)-informlist_element(elementnumber,5))^2)
if informlist_element(elementnumber,2)==1
    k=Transtionmatrix(elementnumber,informlist_element)'*...
        [E*A/L 0 0 -E*A/L 0 0;0 12*E*I/L^3 6*E*I/L^2 0 -12*E*I/L^3 6*E*I/L^2;...
        0 6*E*I/L^2 4*E*I/L 0 -6*E*I/L^2 2*E*I/L;-E*A/L 0 0 E*A/L 0 0;...
        0 -12*E*I/L^3 -6*E*I/L^2 0 12*E*I/L^3 -6*E*I/L^2;...
        0 6*E*I/L^2 2*E*I/L 0 -6*E*I/L^2 4*E*I/L]*...
        Transtionmatrix(elementnumber,informlist_element)
else
    k=E*A/L*Transtionmatrix(elementnumber,informlist_element)'*...
        [1 0 -1 0;0 0 0 0;-1 0 1 0;0 0 0 0]*...
        Transtionmatrix(elementnumber,informlist_element);
end
end
function z=element_Assembly(KK,k,informlist_element,m)
%该函数进行单元刚度矩阵的组装
%输入单元刚度矩阵k
%输出整体刚度矩阵KK
if informlist_element(m,2)==1
    for n1=1:6
        for n2=1:6
        KK(informlist_element(m,n1+8),informlist_element(m,n2+8))=...
            KK(informlist_element(m,n1+8),informlist_element(m,n2+8))+k(n1,n2);
        end
    end
else
for n1=1:4
    for n2=1:4
    dof(1)=9;
    dof(2)=10;
    dof(3)=12;
    dof(4)=13;
    KK(informlist_element(m,dof(n1)),informlist_element(m,dof(n2)))=...
        KK(informlist_element(m,dof(n1)),informlist_element(m,dof(n2)))+k(n1,n2);
    end
end
end
z=KK;
end
function Pe=EqLode(informlist_node,informlist_element)
%该函数进行结构非节点荷载的等效节点荷载计算。
%输入单元信息列表，返回结构在整体坐标系下的等效节点荷载列阵。
Pe=zeros(max(max(informlist_node( : ,4:6))),1);
for i=1:informlist_element(end,1)
     P1=informlist_element(i,16);
     L1=sqrt((informlist_element(i,8)-informlist_element(i,6))^2+...
         (informlist_element(i,7)-informlist_element(i,5))^2);
     if informlist_element(i,2)==1 
         if informlist_element(i,15)==0
             Pe(informlist_element(i,9:14))=0;
         elseif informlist_element(i,15)==1
             Pe(informlist_element(i,9:14))=Pe(informlist_element(i,9:14))+...
                 Transtionmatrix(i,informlist_element)'*...
                 [0 P1/2 -P1*L1/8 0 P1/2 P1*L1/8]';
         else
             Pe(informlist_element(i,9:14))=Pe(informlist_element(i,9:14))+...
                 Transtionmatrix(i,informlist_element)'*...
                 [0 P1*L1/2 -P1*L1^2/12 0 P1*L1/2 P1*L1^2/12]';
         end
     else
         if informlist_element(i,15)==0
             Pe(informlist_element(i,[9 10 12 13]))=0;
         elseif informlist_element(i,15)==1
             Pe(informlist_element(i,[9 10 12 13]))=...
                 Pe(informlist_element(i,[9 10 12 13]))+...
                 Transtionmatrix(i,informlist_element)'*[0 P1/2 0 P1/2]';
         else
             Pe(informlist_element(i,[9 10 12 13]))=...
                 Pe(informlist_element(i,[9 10 12 13]))+...
                 Transtionmatrix(i,informlist_element)'*[0 P1*L1/2 0 P1*L1/2]';
         end
     end
end
end```