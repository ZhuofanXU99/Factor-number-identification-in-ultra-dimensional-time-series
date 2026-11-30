function result = Run_Joint_Han(deps)
%RUN_JOINT_HAN Han configuration II, 30 cells x 100 draws, with new HS losses.
result=Run_Joint(logercp.config('han',deps));
end
