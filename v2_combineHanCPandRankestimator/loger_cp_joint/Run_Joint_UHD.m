function result = Run_Joint_UHD(deps)
%RUN_JOINT_UHD P1, original size 2, 100 fresh paired datasets.
result=Run_Joint(logercp.config('uhd',deps));
end
