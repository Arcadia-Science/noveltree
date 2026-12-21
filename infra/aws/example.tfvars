# Copy to terraform.tfvars (gitignored) and fill in. These values identify the
# account, network, key pair and head node, so they are not committed.

account_id               = "123456789012"
worker_ami_id            = "ami-xxxxxxxxxxxxxxxxx"     # the weeping_willow_batch worker AMI
worker_key_pair          = "key-pair-name"
worker_subnet_ids        = ["subnet-xxxxxxxxxxxxxxxxx", "subnet-yyyyyyyyyyyyyyyyy"]
worker_security_group_id = "sg-xxxxxxxxxxxxxxxxx"

head_node_instance_id                = "i-xxxxxxxxxxxxxxxxx"
head_node_subnet_id                  = "subnet-xxxxxxxxxxxxxxxxx"
head_node_security_group_id          = "sg-yyyyyyyyyyyyyyyyy"
head_node_security_group_name        = "group-name"
head_node_security_group_description = "group description"
head_node_ssh_cidr_blocks            = ["198.51.100.0/24"]
