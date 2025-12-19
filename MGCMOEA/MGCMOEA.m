classdef MGCMOEA < ALGORITHM
% <multi> <real/binary/permutation> <constrained>

%------------------------------- Reference --------------------------------
% A Multi-Criteria Game-driven Constrained Multi-Objective Evolutionary 
% Algorithm, IEEE Transactions on Evolutionary Computation, 2025. 
% DOI: 10.1109/TEVC.2025.3641368.
%------------------------------- Copyright --------------------------------
% Copyright (c) 2023 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    methods
        function main(Algorithm,Problem)
            %% Generate random population
            Population  = Problem.Initialization();
            Archive     = Population;
            UP          = Population;
            Fitness = CalFitness(Population.objs,Population.cons);
            N1=Problem.N;
            N2=Problem.N;

            cons = [Archive.cons;UP.cons];
            cons(cons<0) = 0;
            VAR0 = max(sum(cons,2));
            if VAR0 == 0
                VAR0 = 1;
            end
            X=0;
            t = 1;
            N(t,:) = [N1,N2];
            %% Optimization
            while Algorithm.NotTerminated(Archive)
                %% Udate the epsilon value
                cp  = (-log(VAR0)-6)/log(1-0.5);
                VAR = VAR0*(1-X)^cp;


                Offspring1=[];
                Offspring2=[];
                p=0.1; 

                % Offspring generation 
                if N1 > 0
                    r0      = randperm(2*Problem.N);
                    [r1,r2] = gnR1R2R3(2*Problem.N, r0);

                    r0 = round(r0./2);
                    r1 = round(r1./2);
                    r2 = round(r2./2);
                    [~,Idx] = sort(Fitness);
                    Pbest   = Archive(Idx(1:p*Problem.N));
                    Pop1 = UP(r0(1:N1));
                    Pop2 = Pbest(randi(p*Problem.N,1,N1));
                    Pop3 = Archive(r1(1:N1));
                    Pop4 = UP(r2(1:N1));
                    Offspring1 = OperatorDE_pbest_1(Problem,Pop1,Pop2,Pop3,Pop4);
                end
                if N2>0
                    r0      = randperm(2*Problem.N);
                    [r1,r2] = gnR1R2R3(2*Problem.N, r0);

                    r0 = round(r0./2);
                    r1 = round(r1./2);
                    r2 = round(r2./2);
                    Pop1 = Archive(r0(1:N2));
                    Pop2 = UP(r1(1:N2));
                    Pop3 = UP(r2(1:N2));
                    Offspring2 = OperatorDE_rand_1(Problem,Pop1,Pop2,Pop3);
                end

                Offspring=[Offspring1,Offspring2];

                % Environmental selection
                [Archive,~,Fitness]  = Main_task_EnvironmentalSelection([Archive,UP,Offspring], Problem.N, true);
                Pop = [Archive,UP,Offspring];
                UP = multi_criteria_game_model(Pop,Problem.N,VAR);

                % Dynamic Game Allocation Mechanism
                [N1,N2]=Dynamic_game_allocation_mechanism(Problem,Archive,UP,VAR);

                X=X+1/(Problem.maxFE/Problem.N);

                
            end
            
        end
    end
end


